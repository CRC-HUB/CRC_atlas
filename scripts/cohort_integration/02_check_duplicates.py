"""Compare distinct GSMs using exact, populated SRA identifiers."""
from collections import defaultdict
import json
import re

from common import read_rows, settings, write_rows


def check(rows, records):
    index = defaultdict(set)
    report = []
    for row in rows:
        gsm = row['gsm']
        record = records.get(gsm, {})
        runs = record.get('runs', [])
        hashes = set()
        missing = 0
        for value in row['biosample'].splitlines():
            if value.strip().startswith('SAM'):
                index['BioSample', value.strip()].add(gsm)
        for run in runs:
            for field in ('Run', 'BioSample', 'ReadHash'):
                value = (run.get(field) or '').strip().upper()
                if field == 'ReadHash':
                    if not re.fullmatch(r'[A-F0-9]{32}', value) or not value.strip('0'):
                        missing += 1
                        continue
                    hashes.add(value)
                elif not re.fullmatch(r'(?:[SED]RR|SAM[NED][A-Z]?)\d+', value):
                    continue
                index[field, value].add(gsm)
        covered = bool(hashes) and not missing and record.get('status') == 'verified'
        report.append(dict(gsm=gsm, gse=row['gse'], runs=len(runs), distinct_hashes=len(hashes),
                           complete_hashes=covered, checked_at=record.get('checked_at', ''),
                           reason='' if covered else record.get('reason') or 'Incomplete SRA coverage'))
    hits = [dict(field=field, value=value, gsms='|'.join(sorted(gs)))
            for (field, value), gs in sorted(index.items()) if len(gs) > 1]
    return report, hits


def main():
    cfg, out = settings()
    records = {}
    for path in sorted(cfg['sra'].glob('batch_*.json')):
        for r in json.loads(path.read_text(encoding='utf-8-sig')):
            if r['gsm'] in records and records[r['gsm']] != r:
                raise ValueError(f'Conflicting SRA records for {r["gsm"]}')
            records[r['gsm']] = r
    if not records:
        raise ValueError('Missing SRA batch_*.json files')
    report, hits = check(read_rows(out/'sample_metadata.csv'), records)
    write_rows(out/'hash_coverage.csv', report)
    write_rows(out/'duplicate_flags.csv', hits, ['field', 'value', 'gsms'])
    print(f'Complete hashes: {sum(x["complete_hashes"] for x in report)}/{len(report)}. Shared identifiers: {len(hits)}.')
    if hits:
        raise ValueError('Review duplicate_flags.csv before pooling samples.')


if __name__ == '__main__':
    main()
