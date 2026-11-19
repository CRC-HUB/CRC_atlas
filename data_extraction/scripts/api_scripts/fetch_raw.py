"""Discover GEO supplementary and series matrix files for one GSE.

Examples, run from data_extraction:
  python Pipelines/fetch_raw.py GSE349165
  python Pipelines/fetch_raw.py GSE349165 --download-counts
  python Pipelines/fetch_raw.py GSE349165 --download-all
  python Pipelines/fetch_raw.py GSE349165 --classify-counts
  python Pipelines/fetch_raw.py --classify-csv crc_geo_search_results_with_design_and_species.csv

The default only lists files. --download-all includes series matrices.
Counts are identified by filename heuristics and
must be checked: normalized counts, TPM, FPKM, and raw counts differ. GEO's
"RAW" supplementary archives are not necessarily raw sequencing reads. FASTQ
reads are usually linked through SRA, not downloaded by this script.
"""
import argparse
import csv
import html
import json
import os
import re
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from html.parser import HTMLParser
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.parse import unquote, urlencode, urlparse, urlunparse
from urllib.request import Request, urlopen

GEO_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
USER_AGENT = 'CRC-GEO-supplement-fetch/1.0'
TRUSTED_HOSTS = {'ftp.ncbi.nlm.nih.gov', 'www.ncbi.nlm.nih.gov'}
COUNT_PATTERN = re.compile(r'(?i)(?:^|[^a-z])(?:counts?|featurecounts?|htseq|readcounts?)(?:[^a-z]|$)')
SCREEN_TERMS = re.compile(
    r'(?i)(?<![a-z])(?:TPM|CPM|FPKM|FBKM|RPKM|TMM|bayes(?:ian)?|raw|STAR|Salmon|kallisto|DESeq2)(?![a-z])'
)
STAR_COUNTS = re.compile(r'(?i)(?<![a-z])ReadsPerGene\.out\.tab(?![a-z])')
ESTIMATED_COUNTS = re.compile(r'(?i)(?<![a-z])(?:quant\.sf|abundance\.tsv|(NumReads|est[ _.-]+counts))(?![a-z])')
SINGLE_CELL_COUNTS = re.compile(r'(?i)(?<![a-z])(?:raw|filtered)[ _.-]+feature[ _.-]+bc[ _.-]+matrix(?![a-z])')
TRANSFORMED_TERMS = (
    r'log(?:2)?[ _.-]?(?:CPM|TPM)|size[ _.-]+factor[ _.-]+normali[sz]ed'
    r'|variance[ _.-]+stabili[sz](?:ed|ing|ation)'
)
TRANSFORMED = re.compile(rf'(?i)(?<![a-z])(?:{TRANSFORMED_TERMS})(?![a-z])')
RAW_COUNTS = re.compile(
    r'(?<![a-z])(?:raw|un[- _]?normali[sz]ed|non[- _]?normali[sz]ed)'
    r'(?:[ _.-]+(?:gene(?:[ _.-]+level)?|read|fragment|umi|integer|expression)){0,4}[ _.-]+counts?(?![a-z])',
    re.I,
)
NORMALIZED = re.compile(
    r'(?i)(?<![a-z])(?<!un[- _])(?<!non[- _])(?<!not[- _])'
    rf'(?:TPM|CPM|FPKM|FBKM|RPKM|TMM|normali[sz]ed|rlog|vst|{TRANSFORMED_TERMS})(?![a-z])'
)
RAW_UNAVAILABLE = re.compile(
    r'\b(?:no\s+raw|raw[^.;:]{0,55}\b(?:not|unavailable|excluded)\b)', re.I
)
COUNT_FIELDS = ('count_status', 'count_terms', 'count_evidence')


def series_matrices(accession, *, refresh=False):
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

    headers = {'User-Agent': USER_AGENT}
    if refresh:
        headers['Cache-Control'] = 'no-cache'
    try:
        with urlopen(Request(base, headers=headers), timeout=45) as response:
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


def request_geo_text(accession, target, timeout, before_request=None):
    query = urlencode({'acc': accession, 'targ': target, 'view': 'brief', 'form': 'text'})
    request = Request(GEO_URL + '?' + query, headers={'User-Agent': USER_AGENT})
    for attempt in range(3):
        try:
            if before_request:
                before_request()
            with urlopen(request, timeout=timeout) as response:
                return response.read().decode('utf-8', errors='replace')
        except (HTTPError, URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504): raise
            if attempt == 2: raise
            time.sleep(2 ** attempt)


def geo_metadata(accession, series_only=False, *, timeout=90, before_request=None):
    text = request_geo_text(accession, 'self' if series_only else 'all', timeout, before_request)
    if not re.search(r'^\^SERIES\s*=\s*' + re.escape(accession) + r'\s*$', text, re.I | re.M):
        plain = ' '.join(re.sub(r'<[^>]*>', ' ', html.unescape(text)).split())
        msg = re.search(r'Accession\s+"?' + re.escape(accession) + r'"?\s+(?:is currently private|was deleted)[^.]*\.', plain, re.I)
        raise ValueError(msg.group(0) if msg else 'GEO did not return the requested series in SOFT format')
    return text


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


def classify_counts(accession, metadata=None, *, before_request=None):
    """Screen GEO descriptions and supplementary filenames without opening the files."""
    if metadata is None:
        # Separate targets omit the often large platform record included by targ=all.
        metadata = geo_metadata(accession, series_only=True, timeout=25, before_request=before_request)
        expected = set(re.findall(r'^!Series_sample_id\s*=\s*(GSM\d+)', metadata, re.M))
        if expected:
            samples = request_geo_text(accession, 'gsm', 25, before_request)
            returned = set(re.findall(r'^\^SAMPLE\s*=\s*(GSM\d+)', samples, re.M))
            if returned != expected:
                raise ValueError(f'GEO returned metadata for {len(returned & expected)} of {len(expected)} expected samples')
            metadata = metadata.rstrip() + '\n' + samples
    entries, _ = extract_files(metadata, accession)
    sample, processing, descriptions = '', [], []
    for line in metadata.splitlines():
        if line.startswith('^'):
            sample = line.split('=', 1)[-1].strip() if line.startswith('^SAMPLE') else ''
        if not sample or not line.startswith('!Sample_data_processing'):
            continue
        value = line.split('=', 1)[-1].strip()
        processing.append((sample, value))
        match = re.match(r'supplementary[ _]+files[ _]+format[ _]+and[ _]+content\s*:\s*(.*)', value, re.I)
        if match and entries:
            descriptions.append((sample, match.group(1)))

    terms = set()
    patterns = (SCREEN_TERMS, STAR_COUNTS, ESTIMATED_COUNTS, SINGLE_CELL_COUNTS, TRANSFORMED)
    for value in [text for _, text in processing] + [entry['filename'] for entry in entries]:
        for pattern in patterns:
            for match in pattern.finditer(value):
                term = match.group().upper()
                terms.add({'FBKM': 'FPKM', 'BAYESIAN': 'BAYES'}.get(term, term))

    raw_notes, normalized_notes, ambiguous_notes = [], [], []
    raw_candidates, estimated, single_cell = [], [], []
    for sample, description in descriptions:
        raw = bool(RAW_COUNTS.search(description)) and not RAW_UNAVAILABLE.search(description)
        normalized = bool(NORMALIZED.search(description))
        evidence = f'{sample}: {description}'[:280]
        estimated_matches = list(ESTIMATED_COUNTS.finditer(description))
        if SINGLE_CELL_COUNTS.search(description) and not normalized:
            single_cell.append(evidence)
        elif estimated_matches and (any(match.group(1) for match in estimated_matches) or not (raw or normalized)):
            estimated.append(evidence)
        elif raw and normalized:
            # A single description may explain that the raw counts were transformed.
            ambiguous_notes.append(evidence)
        elif raw:
            raw_notes.append(evidence)
        elif normalized:
            normalized_notes.append(evidence)
        elif STAR_COUNTS.search(description):
            raw_candidates.append(evidence)

    normalized_names, candidate_names = [], []
    for entry in entries:
        name = entry['filename']
        if NORMALIZED.search(name):
            normalized_names.append(name)
        elif SINGLE_CELL_COUNTS.search(name):
            single_cell.append(name)
        elif ESTIMATED_COUNTS.search(name):
            estimated.append(name)
        elif RAW_COUNTS.search(name) or STAR_COUNTS.search(name):
            raw_candidates.append(name)
        elif COUNT_PATTERN.search(name) or re.fullmatch(r'GSE\d+_RAW\.tar(?:\.gz)?', name, re.I):
            candidate_names.append(name)

    normalized_evidence = normalized_notes or normalized_names
    if raw_notes and normalized_evidence:
        status, evidence = 'raw_and_normalized_indicated', [raw_notes[0], normalized_evidence[0]]
    elif raw_notes:
        status, evidence = 'raw_counts_reported', raw_notes[:1]
    elif ambiguous_notes or (raw_candidates and normalized_evidence):
        status = 'needs_review'
        evidence = ambiguous_notes[:1] or [raw_candidates[0], normalized_evidence[0]]
    elif raw_candidates:
        status, evidence = 'raw_count_candidate', raw_candidates[:1]
    elif estimated and single_cell:
        status, evidence = 'needs_review', [estimated[0], single_cell[0]]
    elif estimated:
        status, evidence = 'estimated_count_candidate', estimated[:1] + normalized_evidence[:1]
    elif single_cell:
        status, evidence = 'single_cell_count_candidate', single_cell[:1] + normalized_evidence[:1]
    elif normalized_notes or (normalized_names and not candidate_names):
        status, evidence = 'normalized_file_indicated', normalized_evidence[:1]
    elif candidate_names:
        status, evidence = 'needs_review', candidate_names[:1] + normalized_evidence[:1]
    else:
        status, evidence = 'no_count_file_found', []
    return dict(zip(COUNT_FIELDS, (status, '; '.join(sorted(terms)), ' | '.join(evidence))))


def classify_csv(path, output=None):
    """Screen new or failed rows, checkpoint results, and print the elapsed time."""
    started = time.perf_counter()
    target = output or path
    target_mtime = target.stat().st_mtime_ns if target.exists() else None
    with path.open(encoding='utf-8-sig', newline='') as source:
        reader = csv.DictReader(source)
        if 'gse' not in (reader.fieldnames or []):
            raise ValueError('The input CSV must have a gse column')
        fields = list(dict.fromkeys(reader.fieldnames + list(COUNT_FIELDS)))
        rows = list(reader)
    accessions = [row['gse'].strip().upper() for row in rows]
    if not accessions or any(not re.fullmatch(r'GSE\d+', accession) for accession in accessions):
        raise ValueError('The input CSV must contain valid GSE accessions')

    start_lock = Lock()
    next_start = 0.0

    def pace_requests():
        nonlocal next_start
        with start_lock:
            time.sleep(max(0, next_start - time.monotonic()))
            next_start = time.monotonic() + 0.35

    def screen(accession):
        try:
            return classify_counts(accession, before_request=pace_requests)
        except (OSError, ValueError) as exc:
            return dict(zip(COUNT_FIELDS, ('lookup_failed', '', str(exc))))

    def checkpoint():
        nonlocal target_mtime
        with NamedTemporaryFile(
            mode='w', encoding='utf-8-sig', newline='', dir=target.parent,
            prefix=target.stem + '_screened_', suffix='.csv', delete=False,
        ) as temp:
            staged = Path(temp.name)
            writer = csv.DictWriter(temp, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        for attempt in range(3):
            current_mtime = target.stat().st_mtime_ns if target.exists() else None
            if current_mtime != target_mtime:
                raise ValueError(f'{target} changed during screening. Results saved to {staged.resolve()}')
            try:
                staged.replace(target)
            except PermissionError as exc:
                if attempt == 2:
                    raise PermissionError(f'Could not replace {target}. Results saved to {staged.resolve()}') from exc
                time.sleep(0.25)
            else:
                target_mtime = target.stat().st_mtime_ns
                return

    pending = [(row, accession) for row, accession in zip(rows, accessions)
               if row.get('count_status') in (None, '', 'lookup_failed')]
    already_saved = len(rows) - len(pending)
    print(f'{len(rows)} records, {already_saved} already screened, {len(pending)} to look up', flush=True)
    pool = ThreadPoolExecutor(max_workers=3)
    try:
        tasks = {pool.submit(screen, accession): row for row, accession in pending}
        for i, task in enumerate(as_completed(tasks), 1):
            tasks[task].update(task.result())
            if i % 10 == 0 or i == len(tasks):
                checkpoint()
                print(f'{already_saved + i}/{len(rows)} saved in {time.perf_counter() - started:.1f} s', flush=True)
        if not pending and output is not None and output != path:
            checkpoint()
    finally:
        pool.shutdown(cancel_futures=True)

    print(f'Saved {len(rows)} records to {target.resolve()}')
    totals = Counter(row['count_status'] for row in rows)
    for status, count in sorted(totals.items()):
        print(f'{status}: {count}')
    print(f'Elapsed: {time.perf_counter() - started:.1f} s')
    return int(totals['lookup_failed'] > 0)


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
    parser.add_argument('accession', nargs='?', help='GEO series accession, for example GSE349165')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--download-counts', action='store_true', help='Download only filename-matched count candidates')
    group.add_argument('--download-all', action='store_true', help='Download all supported supplementary and series matrix files (can be large)')
    group.add_argument('--classify-counts', action='store_true', help='Screen one GSE using processing notes and filenames')
    group.add_argument('--classify-csv', type=Path, metavar='CSV', help='Screen GSE accessions in a CSV and add count columns')
    parser.add_argument('--series-only', action='store_true', help='Skip sample-level supplementary files')
    parser.add_argument('--output', type=Path, help='Download directory or output CSV for --classify-csv')
    args = parser.parse_args()
    if args.classify_csv:
        if args.accession or args.series_only:
            parser.error('--classify-csv reads all accessions and includes sample metadata')
        try:
            return classify_csv(args.classify_csv, args.output)
        except (OSError, ValueError) as exc:
            print(f'CSV screening failed: {exc}', file=sys.stderr)
            return 1
    if not args.accession:
        parser.error('Provide a GEO accession or --classify-csv')
    accession = args.accession.strip().upper()
    if not re.fullmatch(r'GSE\d+', accession): parser.error('Accession must be a GSE followed by digits')
    if args.classify_counts:
        if args.series_only or args.output:
            parser.error('--classify-counts uses sample metadata and prints the result')
        try:
            print(json.dumps({'gse': accession, **classify_counts(accession)}, indent=2))
        except (OSError, ValueError) as exc:
            print(f'GEO lookup failed: {exc}', file=sys.stderr)
            return 1
        return 0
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
