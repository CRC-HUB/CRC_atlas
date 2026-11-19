"""Find human colorectal cancer GEO studies or enrich an existing metadata CSV."""

import argparse
import csv
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


EXPERIMENT_TYPE = 'expression profiling by high throughput sequencing'
DISEASE_TERMS = (
    'colorectal cancer', 'colon cancer', 'rectal cancer',
    'colorectal carcinoma', 'colon carcinoma', 'rectal carcinoma',
    'colorectal adenocarcinoma', 'colon adenocarcinoma', 'rectal adenocarcinoma',
)
FILTERS = (
    'GSE[Entry Type] AND "Homo sapiens"[Organism] '
    f'AND "{EXPERIMENT_TYPE}"[DataSet Type] '
    'AND (' + ' OR '.join(f'"{term}"' for term in DISEASE_TERMS) + ')'
)
ENTREZ_URL = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
GEO_SERIES_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
DEFAULT_CATALOG = Path('crc_geo_search_results.csv')
DEFAULT_ENRICHMENT_INPUT = Path('pephub_colorectal_extended.csv')
DEFAULT_ENRICHMENT_OUTPUT = Path('pephub_colorectal_geo_types.csv')
FIELDS = ['gse', 'title', 'geo_release_status', 'sample_count', 'geo_experiment_type', 'geo_overall_design', 'geo_species']


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or 'gse' not in reader.fieldnames:
            raise ValueError(f'{path} must have a gse column')
        return reader.fieldnames, list(reader)


def fetch_geo_series(gse, *, before_request=None):
    """Fetch a validated GEO series in brief SOFT format."""
    if not re.fullmatch(r'GSE\d+', gse, re.I):
        raise ValueError(f'Invalid GSE accession: {gse!r}')
    url = GEO_SERIES_URL + '?' + urlencode({
        'acc': gse, 'targ': 'self', 'view': 'brief', 'form': 'text'})
    request = Request(url, headers={'User-Agent': 'GEO-metadata-research/1.0'})
    for attempt in range(3):
        try:
            if before_request:
                before_request()
            with urlopen(request, timeout=60) as response:
                text = response.read().decode('utf-8', errors='replace')
            if not re.search(r'^\^SERIES\s*=\s*' + re.escape(gse) + r'\s*$', text, re.I | re.M):
                raise ValueError('Response does not contain the requested GEO series')
            return text
        except (HTTPError, URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code != 429 and exc.code < 500:
                raise
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def series_values(record, field):
    return [value.strip() for value in re.findall(
        rf'^!Series_{field}[ \t]*=[ \t]*(.*)$', record, re.I | re.M
    ) if value.strip()]


def entrez_json(endpoint, **params):
    url = f'{ENTREZ_URL}/{endpoint}.fcgi?' + urlencode({'db': 'gds', 'retmode': 'json', **params})
    for attempt in range(3):
        try:
            with urlopen(url, timeout=30) as response:
                result = json.load(response)
            if result.get('error') or result.get('ERROR'):
                raise ValueError(f'NCBI {endpoint} returned {result.get("error") or result["ERROR"]}')
            return result
        except (URLError, TimeoutError) as exc:
            if attempt == 2 or (isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)):
                raise
            time.sleep(2 ** attempt)


def search_accessions():
    """Page through a single GEO search, resolving each hit to a GSE accession."""
    search = entrez_json('esearch', term=FILTERS, retmax=0, usehistory='y')['esearchresult']
    if search.get('errorlist'):
        raise ValueError(f'GEO query contains unrecognized terms: {search["errorlist"]}')
    total = int(search['count'])
    print(f'GEO search matched {total} series before CSV exclusions.', flush=True)
    for start in range(0, total, 200):
        time.sleep(0.4)
        result = entrez_json(
            'esummary', query_key=search['querykey'], WebEnv=search['webenv'],
            retstart=start, retmax=200,
        )['result']
        uids = result['uids']
        if len(uids) != min(200, total - start):
            raise ValueError(f'GEO returned an incomplete search page at offset {start}')
        for uid in uids:
            accession = result[uid].get('accession', '').upper()
            if not re.fullmatch(r'GSE\d+', accession):
                raise ValueError(f'GEO search did not return a series accession for UID {uid}')
            yield accession


def study_row(accession, before_request=None):
    record = fetch_geo_series(accession, before_request=before_request)
    sample_ids = set(series_values(record, 'sample_id'))
    return {
        'gse': accession,
        'title': next(iter(series_values(record, 'title')), ''),
        'geo_release_status': next(iter(series_values(record, 'status')), ''),
        'sample_count': len(sample_ids) if sample_ids else '',
        'geo_experiment_type': '; '.join(series_values(record, 'type')),
        'geo_overall_design': '\n'.join(series_values(record, 'overall_design')),
        'geo_species': '; '.join(dict.fromkeys(series_values(record, 'sample_organism'))),
    }


def enrich_overall_design(input_path, output_path):
    fields, rows = read_csv(input_path)
    extra = ['geo_overall_design', 'geo_design_status']
    if any(name in fields for name in extra):
        raise ValueError('Input already contains GEO overall design columns')

    success = missing = failures = 0
    with output_path.open('x', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extra)
        writer.writeheader()
        handle.flush()
        for index, row in enumerate(rows, 1):
            print(f"{index}/{len(rows)}: {row['gse']}", file=sys.stderr, flush=True)
            row['geo_overall_design'] = ''
            try:
                record = fetch_geo_series(row['gse'].strip())
                row['geo_overall_design'] = '\n'.join(series_values(record, 'overall_design'))
                if row['geo_overall_design']:
                    row['geo_design_status'] = 'ok'
                    success += 1
                else:
                    row['geo_design_status'] = 'not reported'
                    missing += 1
            except (ValueError, HTTPError, URLError, TimeoutError) as exc:
                row['geo_design_status'] = f'error: {exc}'
                failures += 1
                print(f"  {row['geo_design_status']}", file=sys.stderr, flush=True)
            writer.writerow(row)
            handle.flush()
            time.sleep(0.4)
    print(f'Saved {len(rows)} records to {output_path}: {success} found, {missing} not reported, {failures} errors')
    return int(failures > 0)


def enrich_experiment_types(input_path, output_path):
    fields, rows = read_csv(input_path)
    if not {'genome_build', 'status'}.issubset(fields):
        raise ValueError('Input must include gse, genome_build and status columns')
    extra = ['geo_experiment_type', 'geo_lookup_status']
    if any(name in fields for name in extra):
        raise ValueError('Input already contains GEO lookup columns')

    with output_path.open('x', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extra)
        writer.writeheader()
        for index, row in enumerate(rows, 1):
            row['geo_experiment_type'] = ''
            if row['status'] == 'error':
                row['geo_lookup_status'] = 'PEPHub fetch failed; not checked'
            else:
                try:
                    build = json.loads(row['genome_build'])
                    missing = not build.get('values') or build.get('missing_samples', 0) > 0
                    if not missing:
                        row['geo_lookup_status'] = 'not needed: genome build reported'
                    else:
                        print(f"{index}/{len(rows)}: {row['gse']}", file=sys.stderr, flush=True)
                        record = fetch_geo_series(row['gse'])
                        types = series_values(record, 'type')
                        row['geo_experiment_type'] = '; '.join(types)
                        row['geo_lookup_status'] = 'ok' if types else 'no GEO series type found'
                        time.sleep(0.4)
                except (ValueError, TypeError, AttributeError, HTTPError, URLError, TimeoutError) as exc:
                    row['geo_lookup_status'] = f'error: {exc}'
                    time.sleep(0.4)
            writer.writerow(row)
            handle.flush()
    print(f'Saved {len(rows)} records to {output_path}')
    return 0


def retrieve_studies(accessions, excluded, limit, search):
    """Fill the requested quota after exclusions, lookup failures, and eligibility checks."""
    def new_accessions():
        seen = set(excluded)
        for accession in accessions:
            if accession not in seen:
                seen.add(accession)
                yield accession

    lock = Lock()
    next_request = 0.0

    def pace_requests():
        nonlocal next_request
        with lock:
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 0.4

    def fetch(accession):
        try:
            row = study_row(accession, before_request=pace_requests)
        except (OSError, ValueError) as exc:
            print(f'{accession}: could not retrieve the series record: {exc}', file=sys.stderr, flush=True)
            return None
        if search:
            species = {value.strip().casefold() for value in row['geo_species'].split(';')}
            types = {value.strip().casefold() for value in row['geo_experiment_type'].split(';')}
            if species != {'homo sapiens'} or EXPERIMENT_TYPE not in types:
                return None
        return row

    rows, attempted = [], 0
    candidates = new_accessions()
    with ThreadPoolExecutor(max_workers=3) as pool:
        while limit is None or len(rows) < limit:
            size = 25 if limit is None else min(25, limit - len(rows))
            batch = list(islice(candidates, size))
            if not batch:
                break
            rows.extend(row for row in pool.map(fetch, batch) if row is not None)
            attempted += len(batch)
            print(f'{len(rows)} eligible studies retrieved from {attempted} new lookups.', flush=True)
    return rows


def save_results(path, rows, merge):
    fields = FIELDS
    if merge:
        existing_fields, existing = read_csv(path)
        fields = list(dict.fromkeys(existing_fields + FIELDS))
        by_accession = {row['gse'].strip().upper(): row for row in existing}
        if len(by_accession) != len(existing):
            raise ValueError(f'{path} contains duplicate accessions')
        for row in rows:
            saved = by_accession.setdefault(row['gse'], row)
            if not (saved.get('geo_species') or '').strip():
                saved['geo_species'] = row['geo_species']
        rows = list(by_accession.values())

    with NamedTemporaryFile('w', encoding='utf-8-sig', newline='', dir=path.parent,
                            prefix=f'{path.stem}_staged_', suffix='.csv', delete=False) as handle:
        staged = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    try:
        staged.replace(path)
    except PermissionError:
        print(f'Could not replace {path}. Complete results saved to {staged.resolve()}', file=sys.stderr)
        return False
    print(f'Saved {len(rows)} rows to {path.resolve()}')
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--accession-file', type=Path, help='Fetch these whitespace-separated GSE accessions instead of searching')
    modes.add_argument('--overall-design', action='store_true', help='Add GEO overall design to an existing CSV')
    modes.add_argument('--experiment-types', action='store_true',
                       help='Add GEO experiment types for PEPHub rows with missing genome builds')
    parser.add_argument('--input', type=Path, help=f'CSV to enrich (default: {DEFAULT_ENRICHMENT_INPUT})')
    parser.add_argument('--limit', type=int, help='Target number of eligible new studies when searching (default: 10)')
    parser.add_argument('--output', type=Path,
                        help=f'CSV path (default: {DEFAULT_CATALOG}, or {DEFAULT_ENRICHMENT_OUTPUT} for enrichment)')
    parser.add_argument('--exclude-csv', type=Path, help='Skip every GSE already listed in this CSV')
    parser.add_argument('--merge', action='store_true', help='Add new accessions to the existing output CSV')
    args = parser.parse_args()

    if args.overall_design or args.experiment_types:
        if args.merge or args.exclude_csv or args.limit is not None:
            parser.error('--merge, --exclude-csv, and --limit apply to catalog retrieval only')
        enrich = enrich_overall_design if args.overall_design else enrich_experiment_types
        try:
            return enrich(args.input or DEFAULT_ENRICHMENT_INPUT, args.output or DEFAULT_ENRICHMENT_OUTPUT)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'GEO enrichment failed: {exc}', file=sys.stderr)
            return 1

    if args.input:
        parser.error('--input requires --overall-design or --experiment-types')
    limit = 10 if args.limit is None else args.limit
    output = args.output or DEFAULT_CATALOG
    if not 1 <= limit <= 10000:
        parser.error('--limit must be between 1 and 10000')
    if args.exclude_csv and args.exclude_csv.resolve() == output.resolve() and not args.merge:
        parser.error('Use a separate --output CSV or add --merge to update the existing collection')

    if args.accession_file:
        words = args.accession_file.read_text(encoding='utf-8-sig').upper().split()
        accessions = list(dict.fromkeys(word for word in words if word != 'GSE'))
        if any(not re.fullmatch(r'GSE\d+', accession) for accession in accessions):
            parser.error('The accession file must contain only GSE accessions and an optional gse header')
    try:
        excluded = set()
        if args.exclude_csv:
            _, existing = read_csv(args.exclude_csv)
            excluded.update(row['gse'].strip().upper() for row in existing)
        if args.merge:
            _, existing = read_csv(output)
            excluded.update(row['gse'].strip().upper() for row in existing
                            if not args.accession_file or (row.get('geo_species') or '').strip())
        if args.accession_file:
            accessions = [accession for accession in accessions if accession not in excluded]
            if not accessions:
                print('No new GSE accessions to retrieve.')
                return 0
            target = len(accessions)
            rows = retrieve_studies(accessions, excluded, limit=None, search=False)
        else:
            print(f'Query: {FILTERS}\nExcluding {len(excluded)} saved accessions.', flush=True)
            target = limit
            rows = retrieve_studies(search_accessions(), excluded, limit=target, search=True)

        print(f'Retrieved {len(rows)} of {target} requested GEO series records.')
        if rows and not save_results(output, rows, args.merge):
            return 1
        return int(len(rows) != target)
    except (OSError, ValueError, KeyError) as exc:
        print(f'GEO retrieval failed: {exc}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
