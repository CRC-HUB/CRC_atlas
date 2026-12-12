"""Create an unnormalized gene x GSM HDF5 matrix. Never impute missing genes."""
import csv
import gzip
import hashlib
import os

import h5py
import numpy as np

from common import digest, matrix_header, matrix_path, read_rows, settings, write_rows


def block(path, gsms, n):
    header = matrix_header(path)
    positions = [header.index(gsm)+1 for gsm in gsms]
    genes = []
    data = np.empty((n, len(gsms)), dtype='<i4')
    with gzip.open(path, 'rt', encoding='utf-8-sig', newline='') as stream:
        reader = csv.reader(stream, delimiter='\t')
        next(reader)
        for i, row in enumerate(reader):
            if i >= n or len(row) != len(header)+1 or not row[0].isdigit():
                raise ValueError(f'Invalid matrix shape or GeneID in {path} row {i+2}')
            genes.append(row[0])
            vals = [row[j] for j in positions]
            if not all(x.isascii() and x.isdigit() and int(x) <= 2147483647 for x in vals):
                raise ValueError(f'Expected nonnegative integer counts in {path} row {i+2}')
            data[i, :] = vals
    if len(genes) != n or len(set(genes)) != n:
        raise ValueError(f'Incomplete or duplicate genes in {path}')
    return genes, data


def main():
    cfg, out = settings()
    rows = read_rows(out/'sample_metadata.csv')
    gsms = [r['gsm'] for r in rows]
    if read_rows(out/'duplicate_flags.csv') or [r['gsm'] for r in read_rows(out/'hash_coverage.csv')] != gsms:
        raise ValueError('Duplicate or stale sample checks')
    n = cfg['expected_genes']
    data = np.empty((n, len(rows)), dtype='<i4')
    genes = None
    used = set()
    for study in read_rows(out/'study_summary.csv'):
        path = matrix_path(cfg, study['gse'])
        if digest(path) != study['matrix_sha256']:
            raise ValueError(f'Matrix changed since selection: {path}')
        idx = [i for i, r in enumerate(rows) if r['gse'] == study['gse']]
        ids, mat = block(path, [gsms[i] for i in idx], n)
        if genes is None:
            genes = ids
        if ids != genes:
            if set(ids) != set(genes):
                raise ValueError(f'Incompatible gene set for {path}')
            lookup = {v: j for j, v in enumerate(ids)}
            mat = mat[[lookup[v] for v in genes]]
        data[:, idx] = mat
        used.update(idx)
    if len(used) != len(rows) or len(set(gsms)) != len(rows):
        raise ValueError('Incomplete or duplicate GSM roster')
    hashes = [hashlib.sha256(data[:, i].tobytes()).hexdigest() for i in range(len(rows))]
    write_rows(out/'count_fingerprints.csv', [dict(gsm=g, sha256=h) for g,h in zip(gsms, hashes)])
    if len(set(hashes)) != len(rows) or np.any(data.sum(axis=0) == 0):
        raise ValueError('Duplicate count profiles or empty libraries. Inspect count_fingerprints.csv.')
    tmp = out/'raw_counts.h5.tmp'
    with h5py.File(tmp, 'w') as h:
        h.create_dataset('counts', data=data, compression='gzip', shuffle=True, chunks=(min(n,512), min(len(rows),64)))
        h.create_dataset('gene_id', data=np.array(genes, dtype='S'))
        h.create_dataset('gsm', data=np.array(gsms, dtype='S'))
        h.attrs['units'] = 'NCBI GRCh38.p13 unnormalized integer gene counts'
        h.attrs['axes'] = 'GeneID x GSM'
    with h5py.File(tmp, 'r') as h:
        if not np.array_equal(data, h['counts'][:]) or h['gsm'].asstr()[:].tolist() != gsms:
            raise ValueError('HDF5 readback mismatch')
    os.replace(tmp, out/'raw_counts.h5')
    print(f'Verified {n:,} genes x {len(rows)} distinct count profiles.')


if __name__ == '__main__':
    main()
