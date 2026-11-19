"""Download GEO supplementary files and series matrices into one folder per study."""

import argparse
import csv
import os
import re
import shutil
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from http.client import HTTPException
from pathlib import Path
from tempfile import NamedTemporaryFile
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from fetch_raw import USER_AGENT, extract_files, geo_metadata, request_geo_text, secure_url, series_matrices


GIB = 1024 ** 3
GB = 10 ** 9
READ_BLOCK_BYTES = 1024 ** 2
RANGE_BYTES = 64 * READ_BLOCK_BYTES
RAW_STATUSES = {'raw_counts_reported', 'raw_and_normalized_indicated'}
ACCESSION = re.compile(r'GSE\d+')
MANIFEST_FIELDS = ('gse', 'kind', 'filename', 'status', 'bytes', 'path', 'url', 'detail')


class StorageLimit(Exception):
    """A transfer would exceed the available disk space."""


class FileSizeLimit(Exception):
    """A file exceeds the requested size limit."""


def selected_studies(args):
    if args.csv:
        with args.csv.open(encoding='utf-8-sig', newline='') as source:
            reader = csv.DictReader(source)
            needed = {'gse', 'count_status'} if args.reported_raw_counts else {'gse'}
            if not needed.issubset(reader.fieldnames or []):
                raise ValueError(f'{args.csv} is missing required columns: {", ".join(sorted(needed))}')
            accessions = [row['gse'] for row in reader
                          if not args.reported_raw_counts or row['count_status'] in RAW_STATUSES]
    else:
        accessions = args.accessions
    accessions = list(dict.fromkeys(value.strip().upper() for value in accessions))
    skipped = {value.strip().upper() for value in args.skip}
    if any(not ACCESSION.fullmatch(study) for study in set(accessions) | skipped):
        raise ValueError('Provide one or more valid GSE accessions.')
    studies = [study for study in accessions if study not in skipped]
    if not studies:
        raise ValueError('No studies selected after applying exclusions.')
    return studies


def sample_files(gse, metadata, pace):
    expected = set(re.findall(r'^!Series_sample_id[ \t]*=[ \t]*(GSM\d+)', metadata, re.M))
    if not expected:
        return []
    text = request_geo_text(gse, 'gsm', 35, pace)
    returned = set(re.findall(r'^\^SAMPLE[ \t]*=[ \t]*(GSM\d+)', text, re.M))
    if not expected.issubset(returned):
        raise ValueError(f'GEO returned {len(expected & returned)} of {len(expected)} expected samples')
    entries, _ = extract_files(text, gse)
    return [entry for entry in entries if entry['level'] == 'sample' and entry['accession'] in expected]


def archive(entry, gse):
    return entry['level'] == 'series' and entry['filename'].casefold() == f'{gse}_RAW.tar'.casefold()


def discover(gse, pace):
    metadata, supplements, matrices, issues = '', [], [], []
    try:
        metadata = geo_metadata(gse, series_only=True, timeout=35, before_request=pace)
        supplements, _ = extract_files(metadata, gse)
        if not any(archive(entry, gse) and not entry['issue'] for entry in supplements):
            supplements += sample_files(gse, metadata, pace)
    except (OSError, ValueError, HTTPException) as exc:
        issues.append(('supplementary', str(exc)))
    try:
        pace()
        matrices = series_matrices(gse, refresh=True)
    except (OSError, ValueError, HTTPException) as exc:
        issues.append(('series matrix', str(exc)))
    if not matrices:
        # GEO can serve a matrix URL even when the directory listing is empty.
        platforms = dict.fromkeys(re.findall(r'^!Series_platform_id[ \t]*=[ \t]*(GPL\d+)', metadata, re.M))
        names = [f'{gse}_series_matrix.txt.gz']
        if len(platforms) > 1:
            names.extend(f'{gse}-{platform}_series_matrix.txt.gz' for platform in platforms)
        prefix = gse[:-3] + 'nnn' if len(gse) > 6 else 'GSEnnn'
        base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/'
        matrices = [{'level': 'series matrix', 'accession': gse, 'filename': name,
                     'url': base + name, 'issue': '', 'probe': True} for name in names]
    return metadata, supplements, matrices, issues


def destination(folder, entry):
    name = entry['filename']
    is_reserved = getattr(os.path, 'isreserved', lambda value: Path(value).is_reserved())
    if (not name or name in ('.', '..') or name.endswith(('.', ' '))
            or any(char in '<>:"/\\|?*' or ord(char) < 32 for char in name)
            or is_reserved(name)):
        raise ValueError(f'Unsafe GEO filename: {name!r}')
    if entry['level'] == 'series matrix':
        return folder / 'series_matrix' / name
    if entry['level'] == 'sample':
        return folder / 'supplementary' / entry['accession'] / name
    return folder / 'supplementary' / name


def ranged_blocks(url, expected, headers, validator, pace, filename):
    for start in range(0, expected, RANGE_BYTES):
        end = min(start + RANGE_BYTES, expected) - 1
        range_headers = {**headers, 'Range': f'bytes={start}-{end}'}
        if validator:
            range_headers['If-Range'] = validator
        pace()
        with urlopen(Request(url, headers=range_headers), timeout=45) as response:
            secure_url(response.geturl())
            if response.status != 206 or response.headers.get('Content-Range') != f'bytes {start}-{end}/{expected}':
                raise HTTPException(f'GEO returned an invalid byte range for {filename}')
            remaining = end - start + 1
            while remaining:
                block = response.read(min(READ_BLOCK_BYTES, remaining))
                if not block:
                    raise HTTPException(f'GEO ended a byte range early for {filename}')
                remaining -= len(block)
                yield block
            if response.read(1):
                raise HTTPException(f'GEO returned too many bytes for {filename}')
        print(f'{filename} {end + 1:,}/{expected:,} bytes downloaded', flush=True)


def download(entry, target, pace, reserve, max_bytes=None):
    if entry['issue']:
        raise ValueError(entry['issue'])
    url = secure_url(entry['url'])
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_file():
        return 'already_present', target.stat().st_size

    headers = {'User-Agent': USER_AGENT, 'Cache-Control': 'no-cache', 'Accept-Encoding': 'identity'}
    request = Request(url, headers=headers)
    for attempt in range(3):
        try:
            pace()
            with urlopen(request, timeout=45) as response:
                secure_url(response.geturl())
                size_header = response.headers.get('Content-Length', '')
                expected = int(size_header) if size_header.isdigit() else None
                if max_bytes is not None and expected is not None and expected > max_bytes:
                    raise FileSizeLimit(f'File size {expected} bytes exceeds the {max_bytes}-byte limit')
                free = shutil.disk_usage(target.parent).free
                if free - (expected or 0) < reserve:
                    raise StorageLimit(f'File size {expected or "unknown"} bytes would exceed the disk budget')
                if response.headers.get_content_type() == 'text/html' and target.suffix.lower() not in ('.htm', '.html'):
                    raise ValueError('GEO returned an HTML page instead of the file')
                accepts_ranges = response.headers.get('Accept-Ranges', '').strip().lower() == 'bytes'
                if expected is not None and expected > RANGE_BYTES and accepts_ranges:
                    etag = response.headers.get('ETag', '')
                    validator = etag if etag and not etag.startswith('W/') else response.headers.get('Last-Modified')
                    range_url = response.geturl()
                    response.close()
                    blocks = ranged_blocks(range_url, expected, headers, validator, pace, target.name)
                else:
                    blocks = iter(lambda: response.read(READ_BLOCK_BYTES), b'')
                with NamedTemporaryFile(dir=target.parent, suffix='.part', delete=False) as output:
                    partial = Path(output.name)
                    try:
                        written = 0
                        for block in blocks:
                            if max_bytes is not None and written + len(block) > max_bytes:
                                raise FileSizeLimit(f'Transfer stopped at the {max_bytes}-byte limit')
                            if shutil.disk_usage(target.parent).free - len(block) < reserve:
                                raise StorageLimit('Transfer stopped to preserve free disk space')
                            output.write(block)
                            written += len(block)
                        if not written or (expected is not None and written != expected):
                            raise IOError(f'Incomplete file: expected {expected} bytes, received {written}')
                        output.close()
                        try:
                            if os.name == 'nt':
                                partial.rename(target)
                            else:
                                os.link(partial, target)
                        except FileExistsError:
                            return 'already_present', target.stat().st_size
                    finally:
                        output.close()
                        partial.unlink(missing_ok=True)
                return 'downloaded', written
        except (URLError, TimeoutError, HTTPException) as exc:
            if attempt == 2 or (isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)):
                raise
            time.sleep(2 ** attempt)


def run(studies, output, reserve, max_bytes=None):
    output.mkdir(parents=True, exist_ok=True)
    lock = Lock()
    next_request = 0.0

    def pace():
        nonlocal next_request
        with lock:
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 0.35

    totals = Counter()
    downloads = []
    with (output / 'download_manifest.csv').open('w', encoding='utf-8-sig', newline='') as log:
        writer = csv.DictWriter(log, fieldnames=MANIFEST_FIELDS)
        writer.writeheader()

        def report(gse, kind, status, *, name='', size='', target='', url='', detail=''):
            totals[status] += 1
            writer.writerow(dict(zip(MANIFEST_FIELDS, (gse, kind, name, status, size, target, url, detail))))
            log.flush()

        def transfer(gse, entry):
            name, url, kind = entry['filename'], entry['url'], entry['level']
            target = ''
            try:
                path = destination(output / gse, entry)
                target = str(path.relative_to(output))
                status, size = download(entry, path, pace, reserve, max_bytes)
                report(gse, kind, status, name=name, size=size, target=target, url=url)
            except (OSError, ValueError, HTTPException, StorageLimit, FileSizeLimit) as exc:
                status = 'deferred_disk_space' if isinstance(exc, StorageLimit) else 'failed'
                if isinstance(exc, FileSizeLimit):
                    status = 'skipped_size_limit'
                elif entry.get('probe') and isinstance(exc, HTTPError) and exc.code == 404:
                    status = 'matrix_not_found'
                report(gse, kind, status, name=name, target=target, url=url, detail=str(exc))
            return status

        print(f'Downloading GEO files for {len(studies)} studies into {output.resolve()}', flush=True)
        # Collect series matrices first so a large supplement cannot consume their space.
        with ThreadPoolExecutor(max_workers=3) as pool:
            tasks = {pool.submit(discover, gse, pace): gse for gse in studies}
            for i, task in enumerate(as_completed(tasks), 1):
                gse = tasks[task]
                (output / gse).mkdir(exist_ok=True)
                metadata, supplements, matrices, issues = task.result()
                for kind, issue in issues:
                    report(gse, kind, 'listing_issue', detail=issue)
                for matrix in matrices:
                    transfer(gse, matrix)
                downloads.append((gse, metadata, supplements))
                print(f'{i}/{len(studies)} study listings checked ({gse})', flush=True)

        for i, (gse, metadata, supplements) in enumerate(downloads, 1):
            try_sample_files = False
            seen = set()
            for entry in supplements:
                if entry['url'] not in seen:
                    seen.add(entry['url'])
                    status = transfer(gse, entry)
                    try_sample_files |= archive(entry, gse) and status in ('failed', 'deferred_disk_space')
            if try_sample_files and metadata:
                # Recover an unavailable archive without bypassing an explicit size cap.
                try:
                    for entry in sample_files(gse, metadata, pace):
                        if entry['url'] not in seen:
                            seen.add(entry['url'])
                            transfer(gse, entry)
                except (OSError, ValueError, HTTPException) as exc:
                    report(gse, 'sample', 'listing_issue', detail=str(exc))
            print(f'{i}/{len(studies)} supplementary sets checked ({gse})', flush=True)

    for status, count in sorted(totals.items()):
        print(f'{status}: {count}')
    return int(any(totals[status] for status in ('failed', 'listing_issue', 'deferred_disk_space')))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('accessions', nargs='*', metavar='GSE', help='GEO series to download')
    parser.add_argument('--csv', type=Path, help='CSV with a gse column')
    parser.add_argument('--reported-raw-counts', action='store_true',
                        help='Select only CSV rows where GEO reports raw counts')
    parser.add_argument('--skip', action='append', default=[], metavar='GSE',
                        help='Skip a GEO series (repeat to skip multiple studies)')
    parser.add_argument('--output', type=Path, default=Path('geo_downloads'), help='Download directory')
    parser.add_argument('--reserve-gib', type=int, default=5, help='Keep this much disk space free (default: 5 GiB)')
    parser.add_argument('--max-file-gb', type=int, help='Skip files larger than this many GB (1 GB = 1 billion bytes)')
    args = parser.parse_args()
    if bool(args.accessions) == bool(args.csv) or (args.reported_raw_counts and not args.csv):
        parser.error('Provide GSE accessions or --csv; --reported-raw-counts requires --csv.')
    if args.reserve_gib < 1:
        parser.error('--reserve-gib must be at least 1.')
    if args.max_file_gb is not None and args.max_file_gb < 1:
        parser.error('--max-file-gb must be at least 1.')
    try:
        max_bytes = None if args.max_file_gb is None else args.max_file_gb * GB
        return run(selected_studies(args), args.output, args.reserve_gib * GIB, max_bytes)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'{exc}\n')


if __name__ == '__main__':
    raise SystemExit(main())
