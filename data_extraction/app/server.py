import csv
import json
import os
import re
import sqlite3
import sys
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError
from flask import Flask, abort, jsonify, request, send_from_directory

from cell_lines import cell_line_response, snapshot_ready

ROOT = Path(__file__).resolve().parent
GEO_HELPERS = ROOT.parent / 'Pipelines'
if not (GEO_HELPERS / 'fetch_raw.py').is_file():
    GEO_HELPERS = ROOT.parent / 'api_scripts'
sys.path.insert(0, str(GEO_HELPERS))
from fetch_raw import geo_metadata, extract_files, series_matrices
CSV_PATH = ROOT.parent / 'crc_geo_search_results_with_design_and_species.csv'
if not CSV_PATH.is_file():
    CSV_PATH = ROOT.parent / 'Reports' / CSV_PATH.name
GRAPH_PATH = ROOT.parent / 'similarity_results'
DIST = ROOT / 'dist'
app = Flask(__name__, static_folder=DIST / 'assets', static_url_path='/assets')
app.json.ensure_ascii = False
app.json.sort_keys = False

def records():
    with CSV_PATH.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        required = {'gse', 'title', 'sample_count', 'geo_species', 'geo_experiment_type'}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError('The GEO collection CSV is missing required columns')
        return list(reader)

def geo_samples(text, accession):
    """Read sample metadata from a GEO series SOFT response."""
    samples = []
    current = None
    for line in text.splitlines():
        if line.startswith('^'):
            match = re.fullmatch(r'\^SAMPLE\s*=\s*(GSM\d+)\s*', line, re.I)
            current = {'sample_geo_accession': match.group(1).upper()} if match else None
            if current is not None:
                samples.append(current)
            continue
        if current is None:
            continue
        match = re.fullmatch(r'!(Sample_[\w/]+)\s*=\s*(.*)', line, re.I)
        if not match:
            continue
        key, value = match.group(1).lower(), match.group(2).strip()
        if key.startswith('sample_contact_') or key == 'sample_geo_accession':
            continue
        if key in current:
            old = current[key]
            current[key] = [*old, value] if isinstance(old, list) else [old, value]
        else:
            current[key] = value
    found = [sample for sample in samples if accession in (
        sample['sample_series_id'] if isinstance(sample.get('sample_series_id'), list)
        else [sample.get('sample_series_id')]
    )]
    if not found:
        raise ValueError('GEO returned no sample metadata for this study')
    return found

def similarity_graph():
    with (GRAPH_PATH / 'nodes.csv').open(encoding='utf-8-sig', newline='') as f:
        nodes = list(csv.DictReader(f))
    with (GRAPH_PATH / 'edges.csv').open(encoding='utf-8-sig', newline='') as f:
        edges = list(csv.DictReader(f))
    with (GRAPH_PATH / 'run_info.json').open(encoding='utf-8') as f:
        settings = json.load(f)
    settings.pop('input', None)  # Do not expose the source machine's local path.
    ids = [n['gse'] for n in nodes]
    if not ids or any(not x for x in ids) or len(ids) != len(set(ids)):
        raise ValueError('Graph has missing or duplicate study identifiers')
    known = set(ids)
    for edge in edges:
        if edge['source'] not in known or edge['target'] not in known:
            raise ValueError('Graph edge references an unknown study')
        edge['similarity'] = float(edge['similarity'])
        if not 0 <= edge['similarity'] <= 1:
            raise ValueError('Graph similarity must be between 0 and 1')
    return {'nodes': nodes, 'edges': edges, 'settings': settings}


@app.get('/')
def index():
    return send_from_directory(DIST, 'index.html')


@app.get('/healthz')
def health():
    if not (DIST / 'index.html').is_file() or not (DIST / 'assets').is_dir():
        return jsonify(status='unavailable', component='frontend'), 503
    try:
        if not records():
            raise ValueError('The GEO study catalog is empty.')
        similarity_graph()
    except (OSError, csv.Error, ValueError, KeyError, TypeError) as error:
        app.logger.warning('GEO readiness check failed: %s', error)
        return jsonify(status='unavailable', component='geo_catalog'), 503
    try:
        if not snapshot_ready():
            raise ValueError('The cell-line snapshot is empty.')
    except (sqlite3.Error, ValueError) as error:
        app.logger.warning('Cell-line readiness check failed: %s', error)
        return jsonify(status='unavailable', component='cell_lines'), 503
    return jsonify(status='ok')


@app.get('/api/studies')
def studies():
    try:
        return jsonify(records())
    except (OSError, csv.Error, ValueError) as error:
        app.logger.error('Study catalog failed to load: %s', error)
        return jsonify(error='Unable to load the study collection.'), 500


@app.get('/api/similarity')
def similarity():
    try:
        return jsonify(similarity_graph())
    except (OSError, csv.Error, ValueError, KeyError, TypeError) as error:
        app.logger.error('Similarity graph failed to load: %s', error)
        return jsonify(error='Unable to load the similarity graph.'), 500


@app.get('/api/cell-lines', defaults={'subpath': ''})
@app.get('/api/cell-lines/<path:subpath>')
def cell_lines(subpath):
    try:
        path = ('/api/cell-lines/' + subpath) if subpath else '/api/cell-lines'
        payload, status = cell_line_response(path, request.query_string.decode('utf-8', 'replace'))
        return jsonify(payload), status
    except sqlite3.Error as error:
        app.logger.error('Cell-line database query failed: %s', error)
        return jsonify(error='The cell-line database could not be read.'), 503
    except (OSError, csv.Error, ValueError, KeyError, TypeError) as error:
        app.logger.error('Cell-line coverage audit could not be read: %s', error)
        return jsonify(error='The cohort selection audit is unavailable.'), 503


def geo_accession(value):
    if not re.fullmatch(r'GSE\d+', value, re.I):
        abort(404)
    return value.upper()


@app.get('/api/studies/<accession>/files')
def study_files(accession):
    accession = geo_accession(accession)
    try:
        files, relations = extract_files(geo_metadata(accession), accession)
    except (URLError, TimeoutError, ValueError, OSError) as error:
        return jsonify(error=f'Could not load GEO supplementary files: {error}'), 502
    try:
        matrices, matrix_error = series_matrices(accession), ''
    except (URLError, TimeoutError, ValueError, OSError) as error:
        matrices, matrix_error = [], f'Could not check GEO series matrices: {error}'
    return jsonify(accession=accession, files=files, matrices=matrices,
                   matrix_error=matrix_error, relations=relations)


@app.get('/api/studies/<accession>/samples')
def study_samples(accession):
    accession = geo_accession(accession)
    tag = request.args.get('tag') or 'default'
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', tag):
        return jsonify(error='Invalid tag'), 400
    query = urlencode({'tag': tag, 'raw': 'true'})
    url = f'https://pephub-api.databio.org/api/v1/projects/geo/{accession.lower()}?{query}'
    headers = {'Accept': 'application/json', 'User-Agent': 'GEO-study-explorer/1.0'}
    try:
        with urlopen(Request(url, headers=headers), timeout=45) as response:
            data = json.load(response)
        samples = data.get('samples', data.get('sample_list')) if isinstance(data, dict) else None
        if not isinstance(samples, list) or any(not isinstance(sample, dict) for sample in samples):
            raise ValueError('PEPHub returned an unexpected sample table')
        return jsonify(samples=samples)
    except HTTPError as error:
        if error.code == 404 and tag == 'default':
            try:
                return jsonify(samples=geo_samples(geo_metadata(accession), accession))
            except (OSError, ValueError) as geo_error:
                return jsonify(error=f'Could not load GEO sample metadata: {geo_error}'), 502
        return jsonify(error=f'Could not load PEPHub sample metadata: {error}'), 502
    except (URLError, TimeoutError, ValueError) as error:
        return jsonify(error=f'Could not load PEPHub sample metadata: {error}'), 502


@app.errorhandler(404)
def not_found(error):
    if request.path.startswith('/api/'):
        return jsonify(error='Not found'), 404
    return error


if __name__ == '__main__':
    from waitress import serve

    port = int(sys.argv[1]) if len(sys.argv) > 1 else int(os.environ.get('PORT', '8000'))
    default_host = '0.0.0.0' if os.environ.get('RENDER') else '127.0.0.1'
    host = os.environ.get('HOST', default_host)
    print(f'CRC Study Atlas listening on {host}:{port}', flush=True)
    serve(app, host=host, port=port)
