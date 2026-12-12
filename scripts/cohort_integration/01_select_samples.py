"""Select by GEO condition and availability. Keep nonselected GSMs in an audit."""
from collections import Counter, defaultdict
import gzip
import json
import re
import sqlite3

from common import digest, matrix_path, matrix_header, settings, write_rows


def select(gse, rules, roster, header):
    groups = {}
    for arm in ('Normal', 'Tumor', 'exclude'):
        for label in rules.get(arm, []):
            if label in groups:
                raise ValueError(f'{gse}: conflicting group {label}')
            groups[label] = arm
    available = set(header)
    if len(header) != len(available) or not available <= set(roster):
        raise ValueError(f'{gse}: duplicate or unknown matrix GSM')
    pairs = defaultdict(list)
    audit, kept = [], []
    for gsm, r in sorted(roster.items()):
        label = r['condition']
        if len(json.loads(r['gse_ids'])) > 1:
            label = json.loads(label)[gse]
        if label not in groups:
            raise ValueError(f'{gse}: unexpected condition {label}')
        arm = groups[label]
        reason = ('other condition' if arm == 'exclude' else
                  'absent from count matrix' if gsm not in available else '')
        row = dict(gsm=gsm, gse=gse, condition=label, pilot_condition=arm if arm != 'exclude' else '',
                   patient_id='', pairing_source='', paired=False, biosample=r['biosample'],
                   title=r['title'], source_name=r['source_name'], instrument_model=r['instrument_model'],
                   library_selection=r['library_selection'], sex='', age='', exclusion=reason)
        audit.append(row)
        if reason:
            continue
        field = rules.get('patient_field', 'title')
        match = re.search(rules['pattern'], r[field], re.I)
        if not match or not match.group(1).strip():
            raise ValueError(f'{gse}: patient code missing for {gsm}')
        row['patient_id'] = gse + ':' + match.group(1).strip()
        row['pairing_source'] = field
        attrs = dict((key.strip().lower(), value.strip().lower())
                     for part in re.split(r'[,\n]', r['characteristics'])
                     for key, sep, value in [part.partition(':')] if sep)
        row['sex'] = attrs.get('sex', attrs.get('gender', ''))
        row['age'] = attrs.get('age', attrs.get('age at surgery', ''))
        pairs[row['patient_id']].append(row)
    for key, pair in sorted(pairs.items()):
        arms = {r['pilot_condition'] for r in pair}
        if len(arms) != len(pair):
            raise ValueError(f'{key}: repeated patient and condition')
        for field in ('sex', 'age'):
            if len({r[field] for r in pair if r[field]}) > 1:
                raise ValueError(f'{key}: inconsistent {field} across pair')
        for row in sorted(pair, key=lambda r: r['pilot_condition']):
            row['paired'] = len(arms) == 2
            if rules.get('pairs_only') and not row['paired']:
                row['exclusion'] = 'incomplete pair'
            else:
                kept.append(row)
    totals = Counter(r['pilot_condition'] for r in kept)
    if [totals['Tumor'], totals['Normal']] != rules['expected']:
        raise ValueError(f'{gse}: unexpected selection {totals}')
    return kept, audit


def main():
    cfg, out = settings()
    db = sqlite3.connect(':memory:')
    db.deserialize(gzip.decompress(cfg['snapshot'].read_bytes()))
    db.row_factory = sqlite3.Row
    samples, audit, summary = [], [], []
    for gse, rules in cfg['studies'].items():
        roster = {r['gsm']: r for r in db.execute(
            'SELECT * FROM samples WHERE EXISTS (SELECT 1 FROM json_each(gse_ids) WHERE value=?)', (gse,))}
        study = db.execute('SELECT sample_count, conditions FROM studies WHERE gse=?', (gse,)).fetchone()
        if not study or len(roster) != int(study['sample_count']) or set(json.loads(study['conditions'])) != set(
                rules['Tumor'] + rules['Normal'] + rules.get('exclude', [])):
            raise ValueError(f'{gse}: catalog or label drift')
        path = matrix_path(cfg, gse)
        header = matrix_header(path)
        kept, records = select(gse, rules, roster, header)
        audit.extend(records)
        samples.extend(kept)
        n = Counter(r['pilot_condition'] for r in kept)
        summary.append(dict(gse=gse, roster=len(roster), matrix=len(header), selected=len(kept),
                            tumors=n['Tumor'], controls=n['Normal'], pairs=sum(r['paired'] for r in kept)//2,
                            matrix_sha256=digest(path)))
    if len({r['gsm'] for r in samples}) != len(samples):
        raise ValueError('A sample was selected twice across studies')
    write_rows(out/'selection_audit.csv', audit, list(samples[0]))
    write_rows(out/'sample_metadata.csv', [{k: v for k, v in r.items() if k != 'exclusion'} for r in samples])
    write_rows(out/'study_summary.csv', summary)
    print(f'Kept {len(samples)}/{len(audit)} samples with {sum(r["pairs"] for r in summary)} complete pairs.')


if __name__ == '__main__':
    main()
