"""Build the Cell Lines SQLite database with the model data and cohort audit."""

import argparse
import csv
from contextlib import closing
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "app"))
from cell_lines import (
    CATALOG_REPORT, COHORT_AUDIT_DIR, COHORT_EXCLUSIONS, COHORT_REPORTS_VERSION,
    COVERAGE_REPORT, DATABASE, MODEL_COLUMNS, RESPONSE_METRICS, cohort_selection,
    read_cohort_reports,
)


INPUT_DIR = ROOT / "data_load_raw" / "cell_line_inputs"
MODELS_CSV = "crc_61_model_metadata.csv"
EXPRESSION_CSV = "crc_log2tpm_61_drug_screen_models.csv"
RESPONSES_CSV = "crc_merged_drug_response_61_models_ic50_filtered.csv"
SCHEMA = f"""
PRAGMA user_version = {COHORT_REPORTS_VERSION};
CREATE TABLE snapshot_sources (
    filename TEXT PRIMARY KEY,
    sha256 TEXT NOT NULL
);
CREATE TABLE cohort_reports (
    filename TEXT PRIMARY KEY,
    payload TEXT NOT NULL
);
CREATE TABLE models (
    depmap_model_id TEXT PRIMARY KEY,
    sanger_model_id TEXT NOT NULL UNIQUE,
    model_name TEXT NOT NULL,
    {", ".join(f"{column} TEXT" for column in MODEL_COLUMNS[3:])},
    rna_source TEXT
);
CREATE TABLE genes (
    gene_id TEXT PRIMARY KEY,
    gene_symbol TEXT,
    ensembl_gene_id TEXT
);
CREATE TABLE expression (
    model_id TEXT NOT NULL REFERENCES models(depmap_model_id),
    gene_id TEXT NOT NULL REFERENCES genes(gene_id),
    log2_tpm REAL,
    PRIMARY KEY (model_id, gene_id)
) WITHOUT ROWID;
CREATE TABLE drug_responses (
    response_id INTEGER PRIMARY KEY,
    model_id TEXT NOT NULL REFERENCES models(depmap_model_id),
    source TEXT NOT NULL,
    drug_id TEXT,
    drug_name TEXT NOT NULL,
    drug_name_original TEXT,
    target_annotation TEXT,
    pathway_name TEXT,
    mechanism TEXT,
    response_value REAL NOT NULL,
    response_scale TEXT NOT NULL,
    auc REAL
);
CREATE INDEX drug_responses_by_model ON drug_responses (model_id, drug_name COLLATE NOCASE, source);
"""
AUC_COLUMNS = {"GDSC2": "gdsc2_auc", "CTRPv2": "ctrpv2_auc", "PRISM": "prism_auc"}


def open_csv(path):
    return path.open(encoding="utf-8-sig", newline="")


def number(value):
    if value.strip() in ("", "NA"):
        return None
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Expected a finite value, found {value!r}")
    return result


def import_models(db, input_dir):
    with open_csv(input_dir / MODELS_CSV) as source:
        models = list(csv.DictReader(source))
    ids = {row["sanger_model_id"]: row["depmap_model_id"] for row in models}
    if (not models or len(ids) != len(models) or len(set(ids.values())) != len(models)
            or any(not sid or not mid for sid, mid in ids.items())):
        raise ValueError("Model metadata must provide unique Sanger and DepMap IDs.")

    retained = [row for row in models if row["depmap_model_id"] not in COHORT_EXCLUSIONS]
    if not retained:
        raise ValueError("No colorectal models remained after exclusions.")
    fields = ", ".join(MODEL_COLUMNS)
    placeholders = ", ".join("?" for _ in MODEL_COLUMNS)
    db.executemany(
        f"INSERT INTO models ({fields}) VALUES ({placeholders})",
        (tuple(row[key] or None for key in MODEL_COLUMNS) for row in retained),
    )
    return ids


def import_expression(db, input_dir, ids):
    genes_imported = 0
    missing = 0
    with open_csv(input_dir / EXPRESSION_CSV) as source:
        rows = csv.reader(source)
        header = next(rows)
        sanger_ids = header[3:]
        annotations = [next(rows) for _ in range(3)]
        if (header[0] != "model_id" or annotations[0][0] != "model_name"
                or annotations[1][0] != "data_source"
                or annotations[2][:3] != ["gene_symbol", "ensembl_gene_id", "gene_id"]
                or len(sanger_ids) != len(ids) or set(sanger_ids) != ids.keys()
                or any(len(row) != len(header) for row in annotations)):
            raise ValueError("Expression headers do not match the model metadata.")

        columns = [(index, ids[sid]) for index, sid in enumerate(sanger_ids, start=3)
                   if ids[sid] not in COHORT_EXCLUSIONS]
        db.executemany(
            "UPDATE models SET rna_source = ? WHERE depmap_model_id = ?",
            ((annotations[1][index].strip() or None, model_id) for index, model_id in columns),
        )
        genes, values = [], []
        for row in rows:
            if len(row) != len(header) or not row[2]:
                raise ValueError(f"Invalid expression row at line {rows.line_num}.")
            symbol, ensembl, gene_id = row[:3]
            genes.append((gene_id, symbol or None, ensembl or None))
            for index, model_id in columns:
                value = number(row[index])
                missing += value is None
                values.append((model_id, gene_id, value))
            genes_imported += 1
            if len(genes) == 500:
                db.executemany("INSERT INTO genes VALUES (?, ?, ?)", genes)
                db.executemany("INSERT INTO expression VALUES (?, ?, ?)", values)
                genes.clear()
                values.clear()
        db.executemany("INSERT INTO genes VALUES (?, ?, ?)", genes)
        db.executemany("INSERT INTO expression VALUES (?, ?, ?)", values)
    if not genes_imported:
        raise ValueError("The expression table contains no genes.")
    return genes_imported, missing


def import_responses(db, input_dir, ids):
    count = 0
    covered = set()
    with open_csv(input_dir / RESPONSES_CSV) as source:
        for row in csv.DictReader(source):
            model_id = row["depmap_model_id"]
            if ids.get(row["sanger_model_id"]) != model_id:
                raise ValueError(f"Response row {count + 1} has inconsistent cell-line IDs.")
            if model_id in COHORT_EXCLUSIONS:
                continue
            screen = row["response_source"]
            field, scale = RESPONSE_METRICS[screen]
            value = number(row[field])
            if value is None or not row["drug_name"]:
                raise ValueError(f"Missing drug or IC50 for {model_id} in {screen}.")
            auc = number(row[AUC_COLUMNS[screen]]) if screen in AUC_COLUMNS else None
            db.execute(
                """
                INSERT INTO drug_responses (
                    model_id, source, drug_id, drug_name, drug_name_original,
                    target_annotation, pathway_name, mechanism, response_value, response_scale, auc
                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """,
                (model_id, screen, row["drug_id"] or None, row["drug_name"],
                 row["drug_name_original"] or None, row["target_annotation"].strip() or None,
                 (row["gdsc2_pathway_name"] or None) if screen == "GDSC2" else None,
                 (row["prism_moa"] or None) if screen == "PRISM" else None, value, scale, auc),
            )
            count += 1
            covered.add(model_id)
    if covered != set(ids.values()) - COHORT_EXCLUSIONS.keys():
        raise ValueError("A retained cell line has no drug responses.")
    return count


def build_snapshot(input_dir=INPUT_DIR, output=DATABASE, audit_dir=COHORT_AUDIT_DIR):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="cell-lines-build-", dir=output.parent) as staging:
        snapshot = Path(staging) / output.name
        with closing(sqlite3.connect(snapshot)) as db:
            db.row_factory = sqlite3.Row
            db.execute("PRAGMA foreign_keys = ON")
            db.executescript(SCHEMA)
            with db:
                input_paths = [
                    input_dir / name for name in (MODELS_CSV, EXPRESSION_CSV, RESPONSES_CSV)
                ] + [audit_dir / name for name in (CATALOG_REPORT, COVERAGE_REPORT)]
                for path in input_paths:
                    with path.open("rb") as source:
                        digest = hashlib.file_digest(source, "sha256").hexdigest()
                    db.execute("INSERT INTO snapshot_sources VALUES (?, ?)", (path.name, digest))
                reports = read_cohort_reports(audit_dir)
                db.executemany(
                    "INSERT INTO cohort_reports VALUES (?, ?)",
                    ((name, json.dumps(report, ensure_ascii=False)) for name, report in reports.items()),
                )
                ids = import_models(db, input_dir)
                genes, missing = import_expression(db, input_dir, ids)
                responses = import_responses(db, input_dir, ids)
            expected_models = set(ids.values()) - COHORT_EXCLUSIONS.keys()
            actual_models = {row[0] for row in db.execute("SELECT depmap_model_id FROM models")}
            expression_rows = db.execute("SELECT count(*) FROM expression").fetchone()[0]
            if actual_models != expected_models or expression_rows != len(actual_models) * genes:
                raise ValueError("Unexpected model or expression counts.")
            if db.execute("PRAGMA foreign_key_check").fetchone() or (
                db.execute("PRAGMA integrity_check").fetchone()[0] != "ok"
            ):
                raise ValueError("SQLite integrity checks failed.")
            cohort_selection(db)
        snapshot.replace(output)
    for model_id, exclusion in COHORT_EXCLUSIONS.items():
        if model_id in ids.values():
            print(f"Excluded {model_id}. {exclusion['reason']}")
    print(f"Built {output}")
    print(f"{len(actual_models):,} models, {genes:,} genes, {expression_rows:,} expression entries "
          f"({missing:,} missing), {responses:,} drug-response rows.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh-audit", action="store_true",
                        help="Rerun the Broad audit from saved source files before building SQLite.")
    parser.add_argument("--output", type=Path, default=DATABASE, help="Path for the cell-line database.")
    args = parser.parse_args()
    if args.refresh_audit:
        with TemporaryDirectory(prefix="cell-lines-audit-") as staging:
            subprocess.run(
                [sys.executable, "-B", str(COHORT_AUDIT_DIR / "audit_colorectal_cohort.py"),
                 "--output-dir", staging],
                check=True,
            )
            build_snapshot(output=args.output, audit_dir=Path(staging))
    else:
        build_snapshot(output=args.output)


if __name__ == "__main__":
    main()
