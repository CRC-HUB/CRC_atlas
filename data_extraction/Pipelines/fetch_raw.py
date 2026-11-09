"""Discover GEO supplementary and series matrix files for one GSE.

Examples, run from data_extraction:
  python Pipelines/fetch_raw.py GSE349165
  python Pipelines/fetch_raw.py GSE349165 --download-counts
  python Pipelines/fetch_raw.py GSE349165 --download-all

The default only lists files. --download-all includes series matrices.
Counts are identified by filename heuristics and
must be checked: normalized counts, TPM, FPKM, and raw counts differ. GEO's
"RAW" supplementary archives are not necessarily raw sequencing reads. FASTQ
reads are usually linked through SRA, not downloaded by this script.
"""
import argparse
import html
import json
import os
import re
import sys
import time
from html.parser import HTMLParser
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import unquote, urlencode, urlparse, urlunparse
from urllib.request import Request, urlopen

GEO_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
USER_AGENT = 'CRC-GEO-supplement-fetch/1.0'
TRUSTED_HOSTS = {'ftp.ncbi.nlm.nih.gov', 'www.ncbi.nlm.nih.gov'}
COUNT_PATTERN = re.compile(r'(?i)(?:^|[^a-z])(?:counts?|featurecounts?|htseq|readcounts?)(?:[^a-z]|$)')


def series_matrices(accession):
    """List actual GEO series matrix files, including platform-specific matrices."""
    if not re.fullmatch(r'GSE\d+', accession):
        raise ValueError('Invalid GEO series accession')
    prefix = accession[:-3] + 'nnn' if len(accession) > 6 else 'GSEnnn'
    base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{accession}/matrix/'

    class Links(HTMLParser):
        def __init__(self):
            super().__init__(); self.names = set()
        def handle_starttag(self, tag, attrs):
            if tag.lower() != 'a': return
            href = dict(attrs).get('href', '')
            if re.fullmatch(re.escape(accession) + r'(?:-GPL\d+)?_series_matrix\.txt\.gz', href, re.I):
                self.names.add(href)

    try:
        with urlopen(Request(base, headers={'User-Agent': USER_AGENT}), timeout=45) as response:
            secure_url(response.geturl())
            listing = response.read(1024 * 1024 + 1)
    except HTTPError as exc:
        if exc.code == 404: return []
        raise
    if len(listing) > 1024 * 1024: raise ValueError('GEO matrix directory listing is too large')
    parser = Links(); parser.feed(listing.decode('utf-8', errors='replace'))
    return [{'level': 'series matrix', 'accession': accession, 'filename': name,
             'url': base + name, 'count_candidate': False, 'issue': ''}
            for name in sorted(parser.names)]


def geo_metadata(accession, series_only=False):
    query = urlencode({'acc': accession, 'targ': 'self' if series_only else 'all', 'view': 'brief', 'form': 'text'})
    request = Request(GEO_URL + '?' + query, headers={'User-Agent': USER_AGENT})
    for attempt in range(3):
        try:
            with urlopen(request, timeout=90) as response:
                text = response.read().decode('utf-8', errors='replace')
            if not re.search(r'^\^SERIES\s*=\s*' + re.escape(accession) + r'\s*$', text, re.I | re.M):
                plain = ' '.join(re.sub(r'<[^>]*>', ' ', html.unescape(text)).split())
                msg = re.search(r'Accession\s+"?' + re.escape(accession) + r'"?\s+(?:is currently private|was deleted)[^.]*\.', plain, re.I)
                raise ValueError(msg.group(0) if msg else 'GEO did not return the requested series in SOFT format')
            return text
        except (HTTPError, URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504): raise
            if attempt == 2: raise
            time.sleep(2 ** attempt)


def secure_url(value):
    parsed = urlparse(value.strip())
    if parsed.scheme.lower() not in ('ftp', 'https') or (parsed.hostname or '').lower() not in TRUSTED_HOSTS or parsed.username or parsed.password or parsed.port:
        raise ValueError(f'Unsupported supplementary link: {value}')
    return urlunparse(('https', parsed.netloc, parsed.path, '', parsed.query, ''))


def extract_files(text, accession):
    entries, seen, relations = [], set(), []
    current_type, current_accession = None, None
    for line in text.splitlines():
        entity = re.match(r'^\^(SERIES|SAMPLE|PLATFORM)\s*=\s*(\S+)', line, re.I)
        if entity:
            current_type, current_accession = entity.group(1).lower(), entity.group(2).upper()
            continue
        if current_type == 'series' and re.match(r'^!Series_relation\s*=', line, re.I):
            relations.append(line.split('=', 1)[1].strip())
        field = re.match(r'^!(Series|Sample)_supplementary_file(?:_\d+)?\s*=\s*(.*?)\s*$', line, re.I)
        if not field or field.group(2).upper() in ('', 'NONE', 'N/A'): continue
        if field.group(1).lower() != current_type: continue
        raw = field.group(2)
        try:
            url = secure_url(raw); issue = ''
        except ValueError as exc:
            url = raw; issue = str(exc)
        key = (current_accession, url)
        if key in seen: continue
        seen.add(key)
        filename = unquote(Path(urlparse(url).path).name)
        entries.append({'level': current_type, 'accession': current_accession or accession, 'filename': filename,
                        'url': url, 'count_candidate': bool(COUNT_PATTERN.search(filename)), 'issue': issue})
    return entries, relations


def download_file(entry, root):
    if entry['issue']: raise ValueError(entry['issue'])
    url = secure_url(entry['url'])
    name = entry['filename']
    if not name or name in ('.', '..') or '/' in name or '\\' in name or ':' in name or any(ord(c) < 32 for c in name):
        raise ValueError(f'Unsafe file name: {name!r}')
    directory = root / entry['level'] / entry['accession']
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / name
    if target.exists(): raise FileExistsError(f'Already exists, not overwritten: {target}')
    request = Request(url, headers={'User-Agent': USER_AGENT})
    with urlopen(request, timeout=90) as response:
        secure_url(response.geturl())
        expected = response.headers.get('Content-Length')
        expected = int(expected) if expected and expected.isdigit() else None
        # Exclusive creation avoids clobbering an existing file. On failure the
        # partial file is removed so a future run can retry it.
        with target.open('xb') as out:
            try:
                written = 0
                while True:
                    block = response.read(1024 * 1024)
                    if not block: break
                    out.write(block); written += len(block)
                if expected is not None and written != expected:
                    raise IOError(f'Incomplete download: received {written} of {expected} bytes')
            except BaseException:
                out.close(); target.unlink(missing_ok=True); raise
    return target


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('accession', help='GEO series accession, for example GSE349165')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--download-counts', action='store_true', help='Download only filename-matched count candidates')
    group.add_argument('--download-all', action='store_true', help='Download all supported supplementary and series matrix files (can be large)')
    parser.add_argument('--series-only', action='store_true', help='Skip sample-level supplementary files')
    parser.add_argument('--output', type=Path, help='Output folder (default: Pipelines/test_data/GSE accession)')
    args = parser.parse_args()
    accession = args.accession.strip().upper()
    if not re.fullmatch(r'GSE\d+', accession): parser.error('Accession must be a GSE followed by digits')
    try:
        metadata = geo_metadata(accession, args.series_only)
        entries, relations = extract_files(metadata, accession)
    except (ValueError, HTTPError, URLError, TimeoutError) as exc:
        print(f'GEO lookup failed: {exc}', file=sys.stderr); return 1
    matrix_error = None
    try:
        matrices = series_matrices(accession)
    except (ValueError, HTTPError, URLError, TimeoutError, OSError) as exc:
        matrices = []
        matrix_error = exc
    print(f'{accession}: {len(entries)} supplementary file links (series' + (' only' if args.series_only else ' and samples') + ')')
    for i, e in enumerate(entries, 1):
        print(f"{i}. [{e['level']} {e['accession']}] {e['filename']}" + (' [possible count file]' if e['count_candidate'] else '') + (' [unsupported link]' if e['issue'] else ''))
        print(f"   {e['url']}")
    print(f'\n{accession}: {len(matrices)} series matrix file(s)')
    for e in matrices:
        print(f"  [series matrix {e['accession']}] {e['filename']}")
        print(f"   {e['url']}")
    if matrix_error:
        print(f'  Could not check series matrix directory: {matrix_error}', file=sys.stderr)
    elif not matrices:
        print('  No series matrix files found.')
    if relations:
        print('\nRelated records (raw reads may be in SRA):')
        for relation in relations: print('  ' + relation)
    if not args.download_counts and not args.download_all:
        print('\nListing only. Use --download-counts or --download-all to download.')
        return 1 if matrix_error else 0
    selected = [e for e in entries if args.download_all or e['count_candidate']]
    if args.download_all: selected += matrices
    if not selected:
        print('\nNo matching files found. Check the complete listing and GEO record.'); return 1 if matrix_error else 0
    root = args.output if args.output else Path(__file__).resolve().parent / 'test_data' / accession
    failures = 0
    for entry in selected:
        try:
            print(f"Downloading {entry['filename']} ...", flush=True)
            saved = download_file(entry, root)
            print(f'  Saved: {saved}')
        except (ValueError, OSError, HTTPError, URLError, TimeoutError) as exc:
            failures += 1; print(f'  Failed: {exc}', file=sys.stderr)
    print(f'\nSelected {len(selected)} files; failures: {failures}')
    print('Inspect the data format before analysis; count-like names can refer to normalized data.')
    return 1 if failures or matrix_error else 0


if __name__ == '__main__':
    sys.exit(main())
