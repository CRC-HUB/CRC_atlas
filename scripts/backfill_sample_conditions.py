"""Recover study-specific GSM conditions from existing validated LLM results, offline.

Never call a model API, change the study's labels, or guess a sample's group from
accession/order/group sizes. A conflicting or incomplete assignment is reviewable.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import re
import sqlite3


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CACHE = ROOT.parent / 'siftgeo' / 'local_rebuild_inputs' / 'llm_condition_cache'
VERSION_PRIORITY = {'geo-study-conditions-v11': 5, 'geo-study-conditions-v9': 4,
                    'geo-study-replicates-v2': 3, 'geo-study-replicates-v1': 2}


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        return reader.fieldnames, list(reader)


def normal(text):
    return ' '.join(str(text).casefold().split())


def axis_mapping(axis, roster, samples):
    if axis.get('basis') not in ('observed', 'inferred'):
        return None
    mapping = {}
    groups = axis['groups']
    for group in groups:
        label = group['label'].strip()
        if not label or group.get('interpretation', {}).get('interpretable') is False:
            return None
        gsms = group.get('gsms', [])
        if not gsms or not set(gsms) <= roster or len(gsms) != len(set(gsms)):
            return None
        if set(mapping).intersection(gsms):
            return None
        if not any(e.get('gsm') in gsms for e in group.get('evidence', [])):
            return None
        mapping.update(dict.fromkeys(gsms, label))
    if set(mapping) != roster:
        return None
    # Identical source labels cannot prove different assignments if source_name
    # is the only sample-level evidence (a known earlier failure mode).
    if all({e['field'] for e in group.get('evidence', []) if e.get('gsm')} == {'source_name'}
           for group in groups):
        labels_by_source = {}
        for gsm, label in mapping.items():
            source = normal(samples[gsm]['source_name'])
            if not source or labels_by_source.setdefault(source, label) != label:
                return None
    return mapping


def match_labels(mapping, labels):
    by_normal = {normal(label): label for label in labels}
    if len(by_normal) != len(labels) or {normal(v) for v in mapping.values()} != set(by_normal):
        return None
    return {gsm: by_normal[normal(label)] for gsm, label in mapping.items()}


def cached_mapping(result, samples, labels):
    roster = set(samples)
    axes = {a['axis']: a for a in result.get('axes', [])}
    valid = {name: m for name, axis in axes.items() if (m := axis_mapping(axis, roster, samples))}
    names = result.get('condition_axes', [])
    if names and all(name in valid for name in names):
        combined = (valid[names[0]] if len(names) == 1 else
                    {gsm: ' + '.join(f'{name.strip()}: {valid[name][gsm]}' for name in names)
                     for gsm in roster})
        if matched := match_labels(combined, labels):
            return matched
    # An older model response may lack condition_axes, but an independently
    # mapped axis whose exact labels match the current catalogue is sufficient.
    matches = [m for a in valid.values() if (m := match_labels(a, labels))]
    if matches and all(m == matches[0] for m in matches):
        return matches[0]
    return None


def characteristic(sample, key):
    """Read a named submitted GEO characteristic, not arbitrary text matches."""
    values = set()
    for part in re.split(r'\n|[,;](?=\s*[\w /_-]+:)', sample['characteristics']):
        name, sep, value = part.partition(':')
        if sep and normal(name) == normal(key):
            values.add(normal(value))
    return next(iter(values)) if len(values) == 1 else ''


def reviewed_condition(gse, sample):
    """Metadata-reviewed mappings for ten studies whose cached assignments are incomplete.

    The returned label must still be one of the existing study's conditions.
    """
    attr = lambda name: characteristic(sample, name)
    if gse == 'GSE196576':
        return {'cetuximab': 'Cetuximab', 'bevacizumab': 'Bevacizumab',
                'bevacizumab/cetuximab': 'Bevacizumab/Cetuximab'}.get(attr('treatment group'))
    if gse == 'GSE165255':
        return {'tumor': 'Tumor', 'non tumor': 'Adjacent non-tumor',
                'non-tumor': 'Adjacent non-tumor'}.get(attr('sample type'))
    if gse == 'GSE190609':
        source = normal(sample['source_name'])
        if source == 'primary tumor':
            return 'Primary tumor'
        if source in {'peritoneal metastasis', 'lymph node metastasis', 'liver metastasis', 'ovarium metastasis'}:
            return 'Metastasis'
    if gse == 'GSE207194':
        site = {'colon': 'Primary tumor', 'liver': 'Liver metastasis'}.get(attr('tissue'))
        treatment = {'treatment_naive': 'Treatment-naïve', 'trg4-5': 'TRG4-5 (chemotherapy-treated)'}.get(attr('treatment'))
        if site and treatment:
            return f'Tissue site: {site} + Treatment status: {treatment}'
    if gse == 'GSE274551':
        return {'ineligible': 'Ineligible', 'no': 'No clinical benefit',
                'yes': 'Clinical benefit'}.get(attr('clinicalbenefit'))
    if gse == 'GSE227871':
        phenotype = {'xpcoxa-inactive': 'XPCoxa-inactive', 'xpcoxa-active': 'XPCoxa-active'}.get(attr('phenotype'))
        treatment = {'6h oxaliplatin': '6h oxaliplatin', 'untreated': 'Untreated'}.get(attr('treatment'))
        if phenotype and treatment:
            return f'XPCoxa activity phenotype: {phenotype} + Treatment: {treatment}'
    if gse == 'GSE155354':
        return {'untreated': 'Untreated', 'treated 5-fu+iri ic20': '5-FU+Iri IC20',
                'treated 5-fu+iri ic30': '5-FU+Iri IC30'}.get(attr('treatment') or attr('phenotype'))
    if gse == 'GSE113218':
        treatment = {'none': 'Unexposed', '100ng/ml bft2': 'Toxin-exposed'}.get(attr('treatment'))
        time = {'24hr': '1', '48hr': '2'}.get(attr('time point'))
        if treatment and time:
            return f'{treatment} colorectal cells, time point {time}'
    if gse == 'GSE235850':
        return {'colorectal cancer tissues': 'Colorectal cancer tissue',
                'adjacent normal tissues': 'Adjacent normal tissue'}.get(normal(sample['description']))
    if gse == 'GSE312326':
        # GSM9343664 says genotype Control, but its title and distinct library
        # name both identify DKC1 knockdown; the study design confirms shDKC1.
        title, library = normal(sample['title']), normal(sample['description'])
        if title.startswith('scramble_control_') and 'shscrm' in library:
            return 'Control'
        if title.startswith('dkc1_kd_') and 'shdkc1' in library:
            return 'DKC1 knockdown'
    return None


def recover(studies, samples, cache):
    memberships = defaultdict(dict)
    for sample in samples:
        for gse in json.loads(sample['gse_ids']):
            memberships[gse][sample['gsm']] = sample
    candidates = defaultdict(list)
    for path in sorted(cache.glob('*.json')):
        data = json.loads(path.read_text(encoding='utf-8'))
        if data.get('gse') in studies and isinstance(data.get('classification'), dict):
            candidates[data['gse']].append((VERSION_PRIORITY.get(data.get('prompt_version'), 0),
                                            path.name, data))
    by_study = {}; audit = []
    for gse, study in studies.items():
        labels = json.loads(study['conditions'])
        roster = memberships[gse]
        if len(labels) != int(study['n_of_conditions']) or len(labels) != len(set(labels)):
            raise ValueError(f'Invalid condition list for {gse}')
        if len(roster) != int(study['sample_count']):
            raise ValueError(f'Incomplete sample roster for {gse}')
        matched = None; source = ''; reason = ''
        if len(labels) == 1:
            matched = dict.fromkeys(roster, labels[0]); source = 'catalog_single_condition'
        else:
            hits = []
            for priority, filename, saved in candidates[gse]:
                mapping = cached_mapping(saved['classification'], roster, labels)
                if mapping:
                    hits.append((priority, filename, mapping))
            if hits:
                best = max(h[0] for h in hits)
                top = [h for h in hits if h[0] == best]
                if all(h[2] == top[0][2] for h in top):
                    _, source, matched = top[0]
                else:
                    reason = 'Conflicting cached assignments'
            if not matched and not reason:
                reason = 'No complete cached assignment matching current conditions'
            if not matched:
                reviewed = {gsm: reviewed_condition(gse, sample) for gsm, sample in roster.items()}
                if set(reviewed.values()) == set(labels):
                    matched = reviewed
                    source = 'reviewed_geo_metadata'
                    reason = ('GSM9343664: genotype says Control; title and library name both identify DKC1 knockdown.'
                              if gse == 'GSE312326' else '')
        if matched:
            by_study[gse] = matched
        audit.append({'gse': gse, 'sample_count': len(roster), 'conditions': labels,
                      'assigned': len(matched or {}), 'source': source, 'reason': reason,
                      'condition_counts': dict(Counter((matched or {}).values()))})
    return by_study, audit, memberships


def build_snapshot(source, output, studies, samples):
    """Add condition columns without modifying any existing snapshot values."""
    db = sqlite3.connect(':memory:')
    db.deserialize(gzip.decompress(source.read_bytes()))
    db.row_factory = sqlite3.Row
    old_studies = {r['gse']: dict(r) for r in db.execute('SELECT * FROM studies')}
    old_samples = {r['gsm']: dict(r) for r in db.execute('SELECT * FROM samples')}
    if set(old_studies) != {r['gse'] for r in studies} or set(old_samples) != {r['gsm'] for r in samples}:
        raise ValueError('Snapshot and input catalogue accessions differ.')
    for sample in samples:
        if any(sample.get(k) != v for k, v in old_samples[sample['gsm']].items() if k != 'condition'):
            raise ValueError(f'Snapshot metadata differs for {sample["gsm"]}.')
    with db:
        for table, fields in [('studies', ('conditions', 'n_of_conditions')), ('samples', ('condition',))]:
            current = {r[1] for r in db.execute(f'PRAGMA table_info({table})')}
            for field in fields:
                if field not in current:
                    db.execute(f'ALTER TABLE {table} ADD COLUMN {field} TEXT NOT NULL DEFAULT \'\'')
        db.executemany('UPDATE studies SET conditions=?, n_of_conditions=? WHERE gse=?',
                       [(r['conditions'], r['n_of_conditions'], r['gse']) for r in studies])
        db.executemany('UPDATE samples SET condition=? WHERE gsm=?',
                       [(r['condition'], r['gsm']) for r in samples])
    if db.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
        raise ValueError('Updated snapshot failed SQLite integrity check.')
    output.write_bytes(gzip.compress(db.serialize(), mtime=0))
    db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--studies', type=Path, default=ROOT / 'Geo_studies_metadata.csv')
    parser.add_argument('--samples', type=Path, default=ROOT / 'geo_sample_metadata.csv')
    parser.add_argument('--cache', type=Path, default=DEFAULT_CACHE)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--audit', type=Path, required=True)
    parser.add_argument('--snapshot', type=Path)
    parser.add_argument('--snapshot-output', type=Path)
    args = parser.parse_args()
    if bool(args.snapshot) != bool(args.snapshot_output):
        parser.error('--snapshot and --snapshot-output must be supplied together')
    _, studies = read_csv(args.studies)
    fields, samples = read_csv(args.samples)
    by_study, audit, memberships = recover({r['gse']: r for r in studies}, samples, args.cache)
    if 'condition' not in fields:
        fields.append('condition')
    for sample in samples:
        gsms = json.loads(sample['gse_ids'])
        assignments = {gse: by_study[gse][sample['gsm']] for gse in gsms if gse in by_study}
        sample['condition'] = (assignments.get(gsms[0], '') if len(gsms) == 1 else
                               json.dumps(assignments, sort_keys=True, ensure_ascii=False) if assignments else '')
    with args.output.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader(); writer.writerows(samples)
    args.audit.write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding='utf-8')
    if args.snapshot:
        build_snapshot(args.snapshot, args.snapshot_output, studies, samples)
    print(f'{sum(bool(s["condition"]) for s in samples):,}/{len(samples):,} GSMs assigned; '
          f'{len(by_study)}/{len(studies)} studies resolved.')


if __name__ == '__main__':
    main()
