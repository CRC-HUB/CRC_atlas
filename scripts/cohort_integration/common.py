"""Paths are relative to the Atlas repository unless absolute."""
import csv
import gzip
import hashlib
from pathlib import Path
import sys

import yaml

ROOT = Path(__file__).resolve().parents[2]


def settings():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / 'config/pilot_cohort.yaml'
    config = yaml.safe_load(path.read_text(encoding='utf-8'))
    for key in ('snapshot', 'counts', 'output', 'sra'):
        config[key] = ROOT / config[key]
    config['output'].mkdir(parents=True, exist_ok=True)
    return config, config['output']


def matrix_path(config, gse):
    return config['counts'] / gse / f'{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz'


def matrix_header(path):
    with gzip.open(path, 'rt', encoding='utf-8-sig') as stream:
        header = next(csv.reader(stream, delimiter='\t'))
    if not header or header[0] != 'GeneID' or len(header) != len(set(header)):
        raise ValueError(f'Invalid GeneID or duplicate columns in {path}')
    return header[1:]


def read_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def write_rows(path, rows, fields=None):
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
