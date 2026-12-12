"""Mirror a validated CRC Atlas SQLite snapshot into the private Supabase catalog."""

import argparse
from collections import Counter
from contextlib import closing
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sqlite3
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / 'sqlite_snapshots' / 'geo_studies_and_samples.sqlite.gz'
SCHEMA = 'crc_catalog'
STUDY_COLUMNS = (
    'gse', 'title', 'geo_release_status', 'sample_count', 'geo_experiment_type',
    'geo_overall_design', 'geo_species', 'count_status', 'count_terms', 'count_evidence',
    'seq_type', 'contain_treatment', 'contain_cell_lines', 'sample_types',
    'same_condition', 'comparisons', 'treatment_type', 'study_category',
    'conditions', 'n_of_conditions',
)
SAMPLE_COLUMNS = (
    'gsm', 'gse_ids', 'queried_gse_ids', 'title', 'characteristics', 'organism',
    'source_name', 'library_strategy', 'platform_id', 'instrument_model', 'description',
    'data_processing', 'submission_date', 'library_source', 'library_selection', 'molecule',
    'sample_class', 'cohort_group', 'biosample', 'biological_material', 'condition',
)
TABLES = {'studies': STUDY_COLUMNS, 'samples': SAMPLE_COLUMNS}
MEMBERSHIP_COLUMNS = {'gse_ids', 'queried_gse_ids'}


def read_table(db, table, columns):
    actual = tuple(row[1] for row in db.execute(f'PRAGMA table_info({table})'))
    if set(actual) != set(columns) or len(actual) != len(columns):
        raise ValueError(f'Snapshot {table} schema differs from expected column set.')
    fields = ', '.join(f'"{column}"' for column in columns)
    rows = list(db.execute(f'SELECT {fields} FROM {table} ORDER BY {columns[0]}'))
    if not rows or any(any(not isinstance(value, str) for value in row) for row in rows):
        raise ValueError(f'Snapshot {table} must contain nonempty, non-null text records.')
    pattern = r'GSE\d+' if table == 'studies' else r'GSM\d+'
    ids = {row[0] for row in rows}
    if len(ids) != len(rows) or any(not re.fullmatch(pattern, accession) for accession in ids):
        raise ValueError(f'Snapshot {table} contains invalid or duplicate accessions.')
    return rows


def load_snapshot(snapshot):
    """Validate the compressed file before opening any network connection."""
    digest = hashlib.sha256(snapshot.read_bytes()).hexdigest()
    with TemporaryDirectory() as directory:
        path = Path(directory) / 'catalog.sqlite'
        with gzip.open(snapshot, 'rb') as src, path.open('wb') as dst:
            shutil.copyfileobj(src, dst)
        with closing(sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)) as db:
            if db.execute('PRAGMA integrity_check').fetchone() != ('ok',):
                raise ValueError('Snapshot failed SQLite integrity check.')
            rows = {table: read_table(db, table, columns) for table, columns in TABLES.items()}
    study_ids = {row[0] for row in rows['studies']}
    study_conditions = {}
    for row in rows['studies']:
        raw = row[STUDY_COLUMNS.index('conditions')]
        n = row[STUDY_COLUMNS.index('n_of_conditions')]
        labels = json.loads(raw) if raw else []
        if (not isinstance(labels, list) or any(not isinstance(v, str) or not v for v in labels)
                or len(set(labels)) != len(labels) or (str(len(labels)) != n if labels else n not in ('', '0'))):
            raise ValueError(f'Invalid condition list in {row[0]}.')
        study_conditions[row[0]] = set(labels)
    roster = Counter()
    assignments = Counter()
    assigned_labels = {gse: set() for gse in study_ids}
    converted = []
    for row in rows['samples']:
        values = list(row)
        for field in MEMBERSHIP_COLUMNS:
            index = SAMPLE_COLUMNS.index(field)
            accessions = json.loads(values[index])
            if (not isinstance(accessions, list) or (field == 'gse_ids' and not accessions)
                    or any(not isinstance(gse, str) or gse not in study_ids for gse in accessions)
                    or len(accessions) != len(set(accessions))):
                raise ValueError(f'Invalid {field} in {row[0]}.')
            values[index] = accessions
        gse_ids = values[SAMPLE_COLUMNS.index('gse_ids')]
        queried = values[SAMPLE_COLUMNS.index('queried_gse_ids')]
        if not set(queried) <= set(gse_ids):
            raise ValueError(f'Invalid queried memberships in {row[0]}.')
        condition = values[SAMPLE_COLUMNS.index('condition')]
        if condition:
            mapping = {gse_ids[0]: condition} if len(gse_ids) == 1 else json.loads(condition)
            if (not isinstance(mapping, dict) or not set(mapping) <= set(gse_ids)
                    or any(not isinstance(label, str) or label not in study_conditions[gse]
                           for gse, label in mapping.items())):
                raise ValueError(f'Invalid study condition assignment in {row[0]}.')
            for gse, label in mapping.items():
                assignments[gse] += 1
                assigned_labels[gse].add(label)
        roster.update(gse_ids)
        converted.append(tuple(values))
    for row in rows['studies']:
        if int(row[STUDY_COLUMNS.index('sample_count')]) != roster[row[0]] or not roster[row[0]]:
            raise ValueError(f'Snapshot sample roster disagrees with {row[0]} sample_count.')
        gse = row[0]
        if assignments[gse] == roster[gse] and assigned_labels[gse] != study_conditions[gse]:
            raise ValueError(f'Sample assignments do not represent all study conditions in {gse}.')
    rows['samples'] = converted
    return digest, rows


def synchronize(dsn, rows, *, apply):
    from psycopg import connect, sql
    from psycopg.types.json import Jsonb

    def target(table):
        return sql.Identifier(SCHEMA, table)

    def staged(table):
        return sql.Identifier('pg_temp', 'atlas_sync_' + table)

    def columns_sql(columns):
        return sql.SQL(', ').join(map(sql.Identifier, columns))

    def row_sql(alias, columns):
        return sql.SQL('ROW({})').format(sql.SQL(', ').join(
            sql.Identifier(alias, column) for column in columns))

    with connect(dsn, sslmode='require', connect_timeout=15) as connection:
        connection.execute("SET LOCAL lock_timeout = '30s'")
        connection.execute("SET LOCAL statement_timeout = '180s'")
        connection.execute('LOCK TABLE crc_catalog.studies, crc_catalog.samples IN SHARE ROW EXCLUSIVE MODE')
        for table, columns in TABLES.items():
            actual = dict(connection.execute('''
                SELECT column_name, data_type FROM information_schema.columns
                WHERE table_schema = %s AND table_name = %s
            ''', (SCHEMA, table)).fetchall())
            expected = {name: 'jsonb' if name in MEMBERSHIP_COLUMNS else 'text' for name in columns}
            if actual != expected:
                raise ValueError(f'Supabase {table} schema differs from the snapshot schema.')
            connection.execute(sql.SQL('CREATE TEMP TABLE {} (LIKE {}) ON COMMIT DROP').format(
                sql.Identifier('atlas_sync_' + table), target(table)))
            with connection.cursor().copy(sql.SQL('COPY {} ({}) FROM STDIN').format(
                staged(table), columns_sql(columns))) as copy:
                for row in rows[table]:
                    copy.write_row(tuple(Jsonb(value) if column in MEMBERSHIP_COLUMNS else value
                                         for column, value in zip(columns, row)))
            print(f'Staged {len(rows[table]):,} {table}.')
        for table, columns in TABLES.items():
            key = sql.Identifier(columns[0])
            new, = connection.execute(sql.SQL('SELECT count(*) FROM {} s WHERE NOT EXISTS '
                                              '(SELECT 1 FROM {} t WHERE t.{} = s.{})').format(
                staged(table), target(table), key, key)).fetchone()
            removed, = connection.execute(sql.SQL('SELECT count(*) FROM {} t WHERE NOT EXISTS '
                                                  '(SELECT 1 FROM {} s WHERE s.{} = t.{})').format(
                target(table), staged(table), key, key)).fetchone()
            changed, = connection.execute(sql.SQL('SELECT count(*) FROM {} t JOIN {} s USING ({}) '
                                                  'WHERE {} IS DISTINCT FROM {}').format(
                target(table), staged(table), key, row_sql('t', columns), row_sql('s', columns))).fetchone()
            print(f'{table}: {new:,} insert, {changed:,} update, {removed:,} delete.')
        if not apply:
            connection.rollback()
            print('Dry run only; no catalog changes committed.')
            return

        for table, columns in TABLES.items():
            key = sql.Identifier(columns[0])
            updates = sql.SQL(', ').join(sql.SQL('{} = EXCLUDED.{}').format(sql.Identifier(col), sql.Identifier(col))
                                         for col in columns[1:])
            connection.execute(sql.SQL('INSERT INTO {} AS target ({}) SELECT {} FROM {} '
                                       'ON CONFLICT ({}) DO UPDATE SET {} WHERE {} IS DISTINCT FROM {}').format(
                target(table), columns_sql(columns), columns_sql(columns), staged(table), key, updates,
                row_sql('target', columns), row_sql('excluded', columns)))
        for table, columns in reversed(TABLES.items()):
            key = sql.Identifier(columns[0])
            connection.execute(sql.SQL('DELETE FROM {} t WHERE NOT EXISTS '
                                       '(SELECT 1 FROM {} s WHERE s.{} = t.{})').format(
                target(table), staged(table), key, key))
        for table, columns in TABLES.items():
            fields = columns_sql(columns)
            equality = sql.SQL('SELECT EXISTS ((SELECT {} FROM {} EXCEPT SELECT {} FROM {}) '
                               'UNION ALL (SELECT {} FROM {} EXCEPT SELECT {} FROM {}))').format(
                fields, target(table), fields, staged(table), fields, staged(table), fields, target(table))
            if connection.execute(equality).fetchone()[0]:
                raise ValueError(f'{table} verification failed; rolling back the entire sync.')
        print('Verified all study and sample field values against the snapshot; committing atomically.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--snapshot', type=Path, default=SNAPSHOT)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check', action='store_true', help='Validate the snapshot locally.')
    mode.add_argument('--dry-run', action='store_true', help='Preview inserts, updates and deletions without committing.')
    mode.add_argument('--apply', action='store_true', help='Mirror the snapshot in a single transaction.')
    args = parser.parse_args()
    try:
        digest, rows = load_snapshot(args.snapshot)
        print(f'Snapshot SHA-256: {digest}')
        print(f'Validated {len(rows["studies"]):,} studies and {len(rows["samples"]):,} samples.')
        if args.check:
            return 0
        dsn = os.environ.get('SUPABASE_SYNC_DATABASE_URL', '').strip()
        if not dsn:
            raise ValueError('Set SUPABASE_SYNC_DATABASE_URL as a secret environment variable.')
        synchronize(dsn, rows, apply=args.apply)
        return 0
    except (OSError, ValueError, sqlite3.Error) as error:
        print(f'Sync stopped: {error}')
        return 1
    except Exception as error:
        # Do not print a connection URI or database password in action logs.
        print(f'Sync failed ({type(error).__name__}); no partial transaction was committed.')
        return 1


if __name__ == '__main__':
    raise SystemExit(main())
