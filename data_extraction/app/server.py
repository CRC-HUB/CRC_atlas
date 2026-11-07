import csv, json, os, re, sys
from pathlib import Path
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler
from urllib.parse import urlparse, parse_qs, urlencode
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT.parent / 'pephub_strategies_classified.csv'
GRAPH_PATH = ROOT.parent / 'similarity_results'

def parse_json(value, default):
    try: return json.loads(value)
    except (TypeError, ValueError): return default

def records():
    with CSV_PATH.open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for key in ['organism_sample_counts', 'sample_instrument_model', 'sample_library_strategy', 'library_strategy']:
            row[key] = parse_json(row.get(key), {})
    return rows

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
            except (OSError, csv.Error) as e: self.reply({'error': str(e)},500)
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
            except (HTTPError,URLError,TimeoutError,ValueError) as e: self.reply({'error':f'Could not load PEPHub sample metadata: {e}'},502)
            return
        if path.path.startswith('/api/'): self.reply({'error':'Not found'},404); return
        return super().do_GET()

if __name__ == '__main__':
    port=int(sys.argv[1]) if len(sys.argv)>1 else int(os.environ.get('PORT', '8000'))
    host='0.0.0.0' if os.environ.get('RENDER') else '127.0.0.1'
    print(f'GEO explorer listening on {host}:{port}',flush=True)
    ThreadingHTTPServer((host,port),Handler).serve_forever()
