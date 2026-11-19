"""Export GEO sample metadata to CSV from a list of GSE study accessions."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import closing
import csv
from http.client import HTTPException
import json
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory
from threading import Lock
import time

from fetch_raw import geo_metadata, request_geo_text


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT = ROOT / "geo_sample_metadata_by_gse.csv"
GSE = re.compile(r"GSE\d+")
SERIES_SAMPLE = re.compile(r"^!Series_sample_id\s*=\s*(GSM\d+)\s*$", re.I | re.M)
REANALYSIS = re.compile(r"^!Series_relation[ \t]*=[ \t]*Reanalysis of:", re.I | re.M)
SAMPLE = re.compile(r"\^SAMPLE\s*=\s*(GSM\d+)", re.I)
SAMPLE_FIELD = re.compile(r"!Sample_(\w+)\s*=\s*(.*)", re.I)
EXPORT_FIELDS = {
    "title": ("title",),
    "characteristics": ("characteristics_ch1", "characteristics_ch2"),
    "organism": ("organism_ch1", "organism_ch2"),
    "source_name": ("source_name_ch1", "source_name_ch2"),
    "library_strategy": ("library_strategy",),
    "platform_id": ("platform_id",),
    "instrument_model": ("instrument_model",),
    "description": ("description",),
    "data_processing": ("data_processing",),
    "submission_date": ("submission_date",),
    "library_source": ("library_source",),
    "library_selection": ("library_selection",),
    "molecule": ("molecule_ch1", "molecule_ch2"),
}
GEO_FIELDS = {"series_id"} | {key for keys in EXPORT_FIELDS.values() for key in keys}


def read_catalog(catalog_path):
    with catalog_path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if "gse" not in (reader.fieldnames or []):
            raise ValueError(f"{catalog_path} must have a gse column.")
        return [row["gse"] or "" for row in reader]


def parse_samples(text, expected):
    by_sample = {}
    record = None
    for line in text.splitlines():
        if line.startswith("^"):
            gsm = SAMPLE.fullmatch(line)
            record = by_sample.setdefault(gsm[1].upper(), {}) if gsm and gsm[1].upper() in expected else None
        elif record is not None and (field := SAMPLE_FIELD.fullmatch(line)):
            key, value = field[1].lower(), field[2].strip()
            if key in GEO_FIELDS and value:
                record.setdefault(key, []).append(value)
    return {gsm: record for gsm, record in by_sample.items() if record.get("title")}


def fetch_study(gse, pace):
    series = geo_metadata(gse, series_only=True, timeout=45, before_request=pace)
    expected = {gsm.upper() for gsm in SERIES_SAMPLE.findall(series)}
    if not expected:
        if REANALYSIS.search(series) and not request_geo_text(gse, "gsm", 60, pace).strip():
            return {}
        raise ValueError("GEO lists no sample accessions for this series.")
    usable = parse_samples(request_geo_text(gse, "gsm", 60, pace), expected)
    if usable.keys() != expected:
        raise ValueError(f"GEO returned metadata for {len(usable)} of {len(expected)} listed samples.")
    return usable


def field_values(record, keys):
    values = []
    for key in keys:
        value = record.get(key)
        values.extend(value if isinstance(value, list) else [value])
    return "\n".join(dict.fromkeys(v.strip() for v in values if isinstance(v, str) and v.strip()))


def export_samples(database, studies, output):
    samples, queried = defaultdict(dict), defaultdict(set)
    for gse in studies:
        result = database.execute("SELECT payload FROM study_metadata WHERE gse=?", (gse,)).fetchone()
        if result is None or result[0] is None:
            continue
        for gsm, record in json.loads(result[0]).items():
            queried[gsm].add(gse)
            for key, values in record.items():
                samples[gsm].setdefault(key, {}).update(dict.fromkeys(values))
    columns = ["gsm", "gse_ids", "queried_gse_ids", *EXPORT_FIELDS]
    with TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / output.name
        with staged.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            for gsm in sorted(samples, key=lambda accession: int(accession[3:])):
                record = {key: list(values) for key, values in samples[gsm].items()}
                reported = {gse for value in record.get("series_id", []) for gse in GSE.findall(value)}
                writer.writerow({
                    "gsm": gsm,
                    "gse_ids": json.dumps(sorted(reported | queried[gsm])),
                    "queried_gse_ids": json.dumps(sorted(queried[gsm])),
                    **{field: field_values(record, keys) for field, keys in EXPORT_FIELDS.items()},
                })
        staged.replace(output)
    return len(samples)


def run(args):
    accessions = read_catalog(args.catalog) if args.catalog is not None else args.gse
    studies = list(dict.fromkeys(accession.strip().upper() for accession in accessions))
    if not studies or any(not GSE.fullmatch(gse) for gse in studies):
        raise ValueError("Provide one or more valid GSE accessions, such as GSE350441.")
    print(f"Selected {len(studies):,} GEO studies.", flush=True)
    if args.dry_run:
        return 0
    output = args.output.resolve()
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    if args.catalog is not None and args.catalog.resolve() in {output, checkpoint}:
        raise ValueError("Choose an output path separate from the input catalog.")
    output.parent.mkdir(parents=True, exist_ok=True)
    lock = Lock()
    next_request = 0.0

    def pace():
        nonlocal next_request
        with lock:
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 0.4

    failed = 0
    with closing(sqlite3.connect(checkpoint)) as db:
        db.execute("""CREATE TABLE IF NOT EXISTS study_metadata (
            gse TEXT PRIMARY KEY, payload TEXT, error TEXT
        )""")
        complete = {gse for gse, in db.execute("SELECT gse FROM study_metadata WHERE payload IS NOT NULL")}
        pending = [gse for gse in studies if gse not in complete][:args.limit]
        print(f"Fetching {len(pending):,} series. Checkpoint: {checkpoint}", flush=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            futures = {pool.submit(fetch_study, gse, pace): gse for gse in pending}
            for i, future in enumerate(as_completed(futures), 1):
                gse = futures[future]
                try:
                    payload, error = json.dumps(future.result(), ensure_ascii=False), None
                    complete.add(gse)
                except (OSError, HTTPException, ValueError) as exc:
                    payload, error = None, str(exc)
                    failed += 1
                    print(f"{gse}: {error}", flush=True)
                with db:
                    db.execute("""INSERT INTO study_metadata (gse,payload,error) VALUES (?,?,?)
                        ON CONFLICT(gse) DO UPDATE SET payload=excluded.payload, error=excluded.error
                        WHERE excluded.payload IS NOT NULL OR study_metadata.payload IS NULL
                    """, (gse, payload, error))
                if i % 25 == 0 or i == len(pending):
                    print(f"Processed {i:,}/{len(pending):,} requested series.", flush=True)
        completed = len(complete.intersection(studies))
        print(f"Completed {completed:,}/{len(studies):,} series.")
        if completed:
            exported = export_samples(db, studies, output)
            print(f"Saved {exported:,} unique GSMs to {output}")
    return int(failed > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gse", nargs="*", metavar="GSE", help="One or more study accessions.")
    parser.add_argument("--catalog", type=Path, help="CSV containing a gse column instead of accessions on the command line.")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                        help="Path for the generated CSV (default: geo_sample_metadata_by_gse.csv).")
    parser.add_argument("--limit", type=int, help="Maximum number of uncached studies to fetch this run.")
    parser.add_argument("--dry-run", action="store_true", help="Validate and count studies without fetching or writing.")
    args = parser.parse_args()
    if bool(args.gse) == (args.catalog is not None):
        parser.error("Provide GSE accessions or --catalog.")
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be positive")
    try:
        return run(args)
    except (OSError, ValueError, csv.Error, sqlite3.Error) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
