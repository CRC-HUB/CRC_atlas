"""Build, package, or restore the app's GEO SQLite databases."""

# Inputs and outputs
#   The default build reads Geo_studies_metadata.csv and geo_sample_metadata.csv.
#   It writes geo_studies_and_samples.sqlite in app/data. The samples.gse_ids
#   JSON arrays preserve all study memberships within the input catalog.
#   Legacy PEPHub fields in the sample CSV are omitted from the app database.
#   --package compresses existing databases into sqlite_snapshots. --restore
#   restores and validates those snapshots. --include-cell-lines includes
#   cell_lines.sqlite when packaging or restoring.
#
# Functions
#   validate_header checks the required CSV fields.
#   create_table creates a SQLite table from the CSV fields and primary key.
#   build_catalog imports study rows and returns the set of saved GSEs.
#   build_samples imports sample rows and validates their study memberships.
#   validate_snapshot checks integrity and required nonempty tables.
#   package_snapshots and restore_snapshots stage validated gzip or SQLite files.
#   build_from_csv publishes the combined database after validation.
#   main parses the command and selects the build, package, or restore workflow.

import argparse
from contextlib import closing
import csv
import gzip
import json
from pathlib import Path
import re
import shutil
import sqlite3
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "app" / "data"
SNAPSHOTS = ROOT / "sqlite_snapshots"
CATALOG = ROOT / "Geo_studies_metadata.csv"
SAMPLES = ROOT / "geo_sample_metadata.csv"
GEO_DB = "geo_studies_and_samples.sqlite"
TABLES = {GEO_DB: ("studies", "samples")}
LEGACY_GEO_TABLES = {"geo_catalog.sqlite": "studies", "geo_samples.sqlite": "samples"}
CELL_LINE_TABLES = {"cell_lines.sqlite": ("cohort_reports", "models", "genes", "expression", "drug_responses")}
CATALOG_FIELDS = {"gse", "title", "sample_count", "geo_species", "geo_experiment_type"}
SAMPLE_FIELDS = {
    "gsm", "gse_ids", "title", "characteristics", "organism", "source_name", "library_strategy",
    "platform_id", "instrument_model", "description", "data_processing", "submission_date",
    "library_source", "library_selection", "molecule", "sample_class", "cohort_group",
}
GSE = re.compile(r"GSE\d+")
GSM = re.compile(r"GSM\d+")


def validate_header(reader, required, path):
    fields = reader.fieldnames or []
    missing = required - set(fields)
    if missing:
        raise ValueError(f"{path.name} is missing columns: {', '.join(sorted(missing))}")
    if len(fields) != len(set(fields)) or any(not re.fullmatch(r"[a-z][a-z0-9_]*", f) for f in fields):
        raise ValueError(f"{path.name} has invalid or duplicate column names.")
    return fields


def create_table(db, table, fields, key):
    types = [f'"{field}" TEXT NOT NULL' + (" PRIMARY KEY" if field == key else "") for field in fields]
    db.execute(f"CREATE TABLE {table} ({', '.join(types)})")
    return f"INSERT INTO {table} VALUES ({', '.join('?' for _ in fields)})"


def build_catalog(source, db):
    with source.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = validate_header(reader, CATALOG_FIELDS, source)
        insert = create_table(db, "studies", fields, "gse")
        studies = set()
        for row in reader:
            gse = row["gse"]
            if not GSE.fullmatch(gse or ""):
                raise ValueError(f"Invalid GSE on line {reader.line_num} of {source.name}.")
            db.execute(insert, tuple(row[field] for field in fields))
            studies.add(gse)
        return studies


def build_samples(source, db, studies):
    with source.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = [
            field for field in validate_header(reader, SAMPLE_FIELDS, source)
            if not field.startswith("pephub_")
        ]
        insert = create_table(db, "samples", fields, "gsm")
        count = links = 0
        for row in reader:
            gsm = row["gsm"]
            accessions = json.loads(row["gse_ids"])
            if not GSM.fullmatch(gsm or "") or not isinstance(accessions, list) or not accessions:
                raise ValueError(f"Invalid sample or study membership on line {reader.line_num}.")
            if any(not isinstance(gse, str) or not GSE.fullmatch(gse) for gse in accessions):
                raise ValueError(f"Sample {gsm} has an invalid GEO study accession.")
            catalog_accessions = [gse for gse in accessions if gse in studies]
            if not catalog_accessions:
                continue
            if catalog_accessions != accessions:
                row["gse_ids"] = json.dumps(catalog_accessions)
            db.execute(insert, tuple(row[field] for field in fields))
            count += 1
            links += len(set(catalog_accessions))
        return count, links


def validate_snapshot(path, tables):
    with closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        if db.execute("PRAGMA quick_check").fetchone() != ("ok",):
            raise ValueError(f"{path.name} failed the SQLite integrity check.")
        for table in tables:
            if db.execute(f'SELECT 1 FROM "{table}" LIMIT 1').fetchone() is None:
                raise ValueError(f"{path.name} has an empty {table} table.")
        if path.name == GEO_DB:
            names = {row[0] for row in db.execute(
                "SELECT name FROM sqlite_schema WHERE type = 'table' AND name NOT GLOB 'sqlite_*'"
            )}
            if names != set(tables):
                raise ValueError(f"{path.name} must contain the studies and samples tables.")
            invalid = db.execute("""
                SELECT s.gsm FROM samples AS s
                WHERE json_type(s.gse_ids) IS NOT 'array' OR json_array_length(s.gse_ids) = 0
                   OR EXISTS (
                       SELECT 1 FROM json_each(s.gse_ids) AS membership
                       LEFT JOIN studies ON studies.gse = membership.value
                       WHERE studies.gse IS NULL
                   )
                LIMIT 1
            """).fetchone()
            if invalid is not None:
                raise ValueError(f"Sample {invalid[0]} has invalid study memberships.")


def package_snapshots(data_dir, snapshot_dir, snapshots=TABLES):
    snapshot_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=snapshot_dir) as temporary:
        staged = []
        for name, tables in snapshots.items():
            path = data_dir / name
            validate_snapshot(path, tables)
            archive = Path(temporary) / f"{name}.gz"
            with path.open("rb") as source, archive.open("wb") as target:
                with gzip.GzipFile(filename="", mode="wb", fileobj=target, mtime=0, compresslevel=6) as zipped:
                    shutil.copyfileobj(source, zipped, length=1024 * 1024)
            staged.append(archive)
        for archive in staged:
            print(f"Packaged {archive.replace(snapshot_dir / archive.name)}")


def unpack_snapshot(archive, destination):
    with gzip.open(archive, "rb") as source, destination.open("wb") as target:
        shutil.copyfileobj(source, target, length=1024 * 1024)


def restore_legacy_geo_snapshot(snapshot_dir, path):
    with closing(sqlite3.connect(path, uri=True)) as db, db:
        db.execute("BEGIN")
        for name, table in LEGACY_GEO_TABLES.items():
            legacy = path.with_name(name)
            unpack_snapshot(snapshot_dir / f"{name}.gz", legacy)
            alias = f"old_{table}"
            db.execute(f"ATTACH DATABASE ? AS {alias}", (legacy.resolve().as_uri() + "?mode=ro",))
            schema, = db.execute(
                f"SELECT sql FROM {alias}.sqlite_schema WHERE type = 'table' AND name = ?", (table,)
            ).fetchone()
            db.execute(schema)
            db.execute(f"INSERT INTO main.{table} SELECT * FROM {alias}.{table} ORDER BY rowid")


def restore_snapshots(snapshot_dir, output_dir, snapshots=TABLES):
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        for name, tables in snapshots.items():
            path = Path(temporary) / name
            archive = snapshot_dir / f"{name}.gz"
            if name == GEO_DB and not archive.exists() and all(
                (snapshot_dir / f"{legacy}.gz").is_file() for legacy in LEGACY_GEO_TABLES
            ):
                restore_legacy_geo_snapshot(snapshot_dir, path)
            else:
                unpack_snapshot(archive, path)
            validate_snapshot(path, tables)
        for name in snapshots:
            print(f"Restored {(Path(temporary) / name).replace(output_dir / name)}")


def build_from_csv(catalog, samples, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output_dir) as temporary:
        path = Path(temporary) / GEO_DB
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("BEGIN")
            studies = build_catalog(catalog, db)
            count, links = build_samples(samples, db, studies)
        validate_snapshot(path, TABLES[GEO_DB])
        print(f"Saved {path.replace(output_dir / path.name)}")
    print(f"Imported {len(studies):,} studies, {count:,} samples, and {links:,} study memberships.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--restore", action="store_true", help="Restore the combined GEO database from its gzip snapshot.")
    mode.add_argument("--package", action="store_true", help="Package the combined GEO database as a gzip snapshot.")
    parser.add_argument("--include-cell-lines", action="store_true",
                        help="Include the Cell Lines database when packaging or restoring snapshots.")
    parser.add_argument("--catalog", type=Path, default=CATALOG, help="Catalog CSV for a rebuild.")
    parser.add_argument("--samples", type=Path, default=SAMPLES, help="Sample metadata CSV for a rebuild.")
    parser.add_argument("--output-dir", type=Path, default=DATA, help="Directory for the SQLite databases.")
    parser.add_argument("--snapshot-dir", type=Path, default=SNAPSHOTS, help="Directory for the gzip snapshots.")
    args = parser.parse_args()
    if args.include_cell_lines and not (args.restore or args.package):
        parser.error("--include-cell-lines requires --restore or --package.")
    snapshots = TABLES | CELL_LINE_TABLES if args.include_cell_lines else TABLES
    if args.restore:
        restore_snapshots(args.snapshot_dir, args.output_dir, snapshots)
    elif args.package:
        package_snapshots(args.output_dir, args.snapshot_dir, snapshots)
    else:
        build_from_csv(args.catalog, args.samples, args.output_dir)


if __name__ == "__main__":
    main()
