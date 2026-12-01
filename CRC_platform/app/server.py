import csv
from contextlib import closing
import json
import os
import re
import sqlite3
import sys
from pathlib import Path
from urllib.error import URLError
from flask import Flask, abort, jsonify, request, send_from_directory

from assay_classification import ASSAY_MAPPING_VERSION, study_assays
from cell_lines import cell_line_response, snapshot_ready

ROOT = Path(__file__).resolve().parent
GEO_HELPERS = ROOT.parent / 'scripts' / 'api_scripts'
sys.path.insert(0, str(GEO_HELPERS))
from fetch_geo_data import geo_metadata, extract_files, series_matrices
CATALOG_DB = ROOT / 'data' / 'geo_catalog.sqlite'
SAMPLES_DB = ROOT / 'data' / 'geo_samples.sqlite'
GRAPH_PATH = ROOT.parent / 'similarity_results'
DIST = ROOT / 'dist'
app = Flask(__name__, static_folder=DIST / 'assets', static_url_path='/assets')
app.json.ensure_ascii = False
app.json.sort_keys = False

SAMPLE_COLUMNS = {
    'gsm': 'sample_geo_accession',
    'gse_ids': 'sample_series_id',
    'title': 'sample_title',
    'characteristics': 'sample_characteristics_ch1',
    'organism': 'sample_organism_ch1',
    'source_name': 'sample_source_name_ch1',
    'library_strategy': 'sample_library_strategy',
    'platform_id': 'sample_platform_id',
    'instrument_model': 'sample_instrument_model',
    'description': 'sample_description',
    'data_processing': 'sample_data_processing',
    'submission_date': 'sample_submission_date',
    'library_source': 'sample_library_source',
    'library_selection': 'sample_library_selection',
    'molecule': 'sample_molecule_ch1',
    'sample_class': 'sample_class',
    'cohort_group': 'cohort_group',
}
SAMPLE_ANNOTATIONS = ('biosample', 'biological_material', 'seq_type')


def open_geo_db(path):
    connection = sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)
    connection.row_factory = sqlite3.Row
    return connection

def records():
    with closing(open_geo_db(CATALOG_DB)) as db:
        return [dict(row) for row in db.execute("SELECT * FROM studies ORDER BY rowid")]


def require_catalog_study(accession):
    with closing(open_geo_db(CATALOG_DB)) as db:
        if db.execute("SELECT 1 FROM studies WHERE gse = ?", (accession,)).fetchone() is None:
            abort(404)


def saved_geo_samples(accession):
    require_catalog_study(accession)
    with closing(open_geo_db(SAMPLES_DB)) as db:
        available = {column['name'] for column in db.execute('PRAGMA table_info(samples)')}
        columns = {**SAMPLE_COLUMNS, **{field: field for field in SAMPLE_ANNOTATIONS if field in available}}
        projection = ', '.join(f's.{field}' for field in columns)
        rows = db.execute(f"""
            SELECT {projection}
            FROM sample_studies AS membership
            JOIN samples AS s ON s.gsm = membership.gsm
            WHERE membership.gse = ?
            ORDER BY s.rowid
        """, (accession,))
        return [{key: json.loads(row[field]) if field == 'gse_ids' else row[field]
                 for field, key in columns.items()} for row in rows]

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
    visible = known & {row['gse'] for row in records()}
    nodes = [node for node in nodes if node['gse'] in visible]
    edges = [edge for edge in edges if edge['source'] in visible and edge['target'] in visible]
    connected = {endpoint for edge in edges for endpoint in (edge['source'], edge['target'])}
    settings.update(records=len(nodes), edges=len(edges), isolated=len(visible - connected))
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
    except (OSError, csv.Error, sqlite3.Error, ValueError, KeyError, TypeError) as error:
        app.logger.warning('GEO readiness check failed: %s', error)
        return jsonify(status='unavailable', component='geo_catalog'), 503
    try:
        with closing(open_geo_db(SAMPLES_DB)) as db:
            if db.execute("SELECT gsm FROM sample_studies LIMIT 1").fetchone() is None:
                raise ValueError('The GEO sample database is empty.')
    except (sqlite3.Error, ValueError) as error:
        app.logger.warning('GEO sample readiness check failed: %s', error)
        return jsonify(status='unavailable', component='geo_samples'), 503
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
        return jsonify([
            {
                **row,
                'assay_mapping_version': ASSAY_MAPPING_VERSION,
                'assays': study_assays(row.get('seq_type'), row['gse']),
            }
            for row in records()
        ])
    except (OSError, sqlite3.Error, ValueError) as error:
        app.logger.error('Study catalog failed to load: %s', error)
        return jsonify(error='Unable to load the study collection.'), 500


@app.get('/api/samples/count')
def sample_count():
    try:
        with closing(open_geo_db(SAMPLES_DB)) as db:
            return jsonify(unique_samples=db.execute("SELECT COUNT(*) FROM samples").fetchone()[0])
    except sqlite3.Error as error:
        app.logger.error('GEO sample count query failed: %s', error)
        return jsonify(error='The GEO sample count could not be read.'), 503


@app.get('/api/similarity')
def similarity():
    try:
        return jsonify(similarity_graph())
    except (OSError, csv.Error, sqlite3.Error, ValueError, KeyError, TypeError) as error:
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
        require_catalog_study(accession)
        files, relations = extract_files(geo_metadata(accession), accession)
    except sqlite3.Error as error:
        app.logger.error('GEO catalog query failed for %s: %s', accession, error)
        return jsonify(error='The GEO study catalog could not be read.'), 503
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
    try:
        return jsonify(samples=saved_geo_samples(accession))
    except (sqlite3.Error, ValueError) as error:
        app.logger.error('GEO sample database query failed for %s: %s', accession, error)
        return jsonify(error='The GEO sample metadata could not be read.'), 503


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
