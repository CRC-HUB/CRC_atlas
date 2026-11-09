import csv, json, os, re, sys
from pathlib import Path
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from urllib.parse import urlparse, parse_qs, urlencode
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'Pipelines'))
from fetch_raw import geo_metadata, extract_files, series_matrices
CSV_PATH = ROOT.parent / 'crc_geo_search_results_with_design_and_species.csv'
GRAPH_PATH = ROOT.parent / 'similarity_results'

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

class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs): super().__init__(*args, directory=str(ROOT / 'dist'), **kwargs)
    def reply(self, data, status=200):
        raw=json.dumps(data, ensure_ascii=False).encode('utf-8')
        self.send_response(status); self.send_header('Content-Type','application/json; charset=utf-8'); self.send_header('Content-Length',str(len(raw))); self.end_headers(); self.wfile.write(raw)
    def do_GET(self):
        path=urlparse(self.path)
        if path.path == '/api/similarity':
            try: self.reply(similarity_graph())
            except (OSError, csv.Error, ValueError, KeyError, TypeError) as e: self.reply({'error': f'Cannot load similarity graph: {e}'}, 500)
            return
        if path.path == '/api/studies':
            try: self.reply(records())
            except (OSError, csv.Error, ValueError) as e: self.reply({'error': str(e)},500)
            return
        match=re.fullmatch(r'/api/studies/(GSE\d+)/files',path.path,re.I)
        if match:
            accession=match.group(1).upper()
            try:
                files, relations=extract_files(geo_metadata(accession), accession)
            except (HTTPError, URLError, TimeoutError, ValueError, OSError) as e:
                self.reply({'error': f'Could not load GEO supplementary files: {e}'}, 502)
                return
            try:
                matrices=series_matrices(accession); matrix_error=''
            except (HTTPError, URLError, TimeoutError, ValueError, OSError) as e:
                matrices=[]; matrix_error=f'Could not check GEO series matrices: {e}'
            self.reply({'accession': accession, 'files': files, 'matrices': matrices, 'matrix_error': matrix_error, 'relations': relations})
            return
        match=re.fullmatch(r'/api/studies/(GSE\d+)/samples',path.path,re.I)
        if match:
            gse=match.group(1).lower(); tag=parse_qs(path.query).get('tag',['default'])[0]
            if not re.fullmatch(r'[A-Za-z0-9_.-]+',tag): self.reply({'error':'Invalid tag'},400); return
            url='https://pephub-api.databio.org/api/v1/projects/geo/'+gse+'?'+urlencode({'tag':tag,'raw':'true'})
            try:
                with urlopen(Request(url,headers={'Accept':'application/json','User-Agent':'GEO-study-explorer/1.0'}),timeout=45) as res: data=json.load(res)
                samples=data.get('samples',data.get('sample_list')) if isinstance(data,dict) else None
                if not isinstance(samples,list) or any(not isinstance(s,dict) for s in samples): raise ValueError('PEPHub returned an unexpected sample table')
                self.reply({'samples':samples})
            except HTTPError as e:
                if e.code == 404 and tag == 'default':
                    try:
                        accession = gse.upper()
                        self.reply({'samples': geo_samples(geo_metadata(accession), accession)})
                    except (OSError, ValueError) as geo_error:
                        self.reply({'error': f'Could not load GEO sample metadata: {geo_error}'}, 502)
                else:
                    self.reply({'error': f'Could not load PEPHub sample metadata: {e}'}, 502)
            except (URLError,TimeoutError,ValueError) as e: self.reply({'error':f'Could not load PEPHub sample metadata: {e}'},502)
            return
        if path.path.startswith('/api/'): self.reply({'error':'Not found'},404); return
        return super().do_GET()

if __name__ == '__main__':
    port=int(sys.argv[1]) if len(sys.argv)>1 else int(os.environ.get('PORT', '8000'))
    host='0.0.0.0' if os.environ.get('RENDER') else '127.0.0.1'
    print(f'GEO explorer listening on {host}:{port}',flush=True)
    ThreadingHTTPServer((host,port),Handler).serve_forever()
