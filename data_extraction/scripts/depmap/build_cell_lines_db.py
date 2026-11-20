"""Build the Cell Lines SQLite database with the model data and cohort audit."""

# Inputs and outputs
#   The default build reads the curated model metadata, log2(TPM + 1)
#   expression, and IC50 response CSVs plus cohort_audit.json in
#   input_data/cell_line_inputs. --use-saved-audit selects the same path.
#   --refresh-audit recomputes the report data in memory from the sources
#   in local_rebuild_inputs/DepMap. Both modes use the same curated CSVs.
#   Writes app/data/cell_lines.sqlite by default. It stores model annotations,
#   expression, responses, cohort reports, and input checksums. The builder
#   excludes HCC-56 (ACH-000467) and validates the retained cohort.
#
# Functions
#   Shared input readers and audit
#     open_csv and read_csv read CSVs with UTF-8 BOM support.
#     numeric tests for finite numbers in source screen records.
#     canonical_header_index reads Sanger model IDs from a compressed matrix.
#     verify_audit_sources checks pinned source files against their checksums.
#     prism_coverage counts PRISM secondary curves with numeric AUC and IC50.
#     gdsc_coverage scans a GDSC workbook for response counts by Sanger ID.
#     compare_models compares Broad and Sanger selections and builds the summary.
#     audit_availability cross-references Sanger IDs and checks RNA and screen coverage.
#     normalize_cell_line_name standardizes labels used in the CCLE crosswalk.
#     audit_ccle verifies the CCLE source and matches its drug rows to Broad IDs.
#     audit_drug_screens assembles RNA and drug-screen coverage for each candidate.
#     audit_cohort runs the full audit and returns the two report payloads.
#   SQLite import
#     number converts curated numeric values and maps blank or NA cells to NULL.
#     import_models validates the cell-line IDs and inserts metadata.
#     import_expression checks matrix headers and imports gene expression.
#     import_responses validates response rows and writes the original IC50 scales.
#     build_snapshot stores the data and cohort reports, validates the database,
#     and publishes it after the checks pass.
#     main selects the saved or refreshed audit and runs the build.
#   Shared app helpers
#     read_cohort_reports loads the saved cohort audit.
#     cohort_selection checks that the audit agrees with the retained models.

import argparse
from collections import Counter, defaultdict
import csv
from contextlib import closing
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
import sys
from tempfile import TemporaryDirectory
from xml.etree.ElementTree import iterparse
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "app"))
from cell_lines import (
    CATALOG_REPORT, COHORT_AUDIT_DIR, COHORT_AUDIT_FILE, COHORT_EXCLUSIONS, COHORT_REPORTS_VERSION,
    COVERAGE_REPORT, DATABASE, MODEL_COLUMNS, RESPONSE_METRICS, cohort_selection,
    read_cohort_reports,
)


DEPMAP = ROOT / "local_rebuild_inputs" / "DepMap"
BROAD = DEPMAP / "broad_depmap_24Q4"
SANGER = DEPMAP / "sanger_crc_rnaseq"
SANGER_EXTRACTS = SANGER / "results" / "all_crc"
CACHE = BROAD / ".source_cache"
BROAD_MODELS = BROAD / "Model.csv"
BROAD_PROFILES = BROAD / "OmicsProfiles.csv"
RNA = BROAD / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
SANGER_MODELS = SANGER / "model_list_20261013.csv"
SANGER_CRC_MODELS = SANGER / "colorectal_models.csv"
SANGER_COVERAGE = SANGER_EXTRACTS / "cell_line_coverage.csv"
SANGER_TPM = SANGER_EXTRACTS / "crc_rsem_tpm.csv.gz"
SANGER_COUNTS = SANGER_EXTRACTS / "crc_rsem_expected_count.csv.gz"
GDSC1 = CACHE / "GDSC1_fitted_dose_response_27Oct23.xlsx"
GDSC2 = SANGER / ".source_cache" / "GDSC2_fitted_dose_response_27Oct23.xlsx"
PRISM = SANGER / "prism_comparison" / "secondary-screen-dose-response-curve-parameters.csv"
PRISM_19Q4_PRIMARY = CACHE / "prism_19q4_primary_logfoldchange.csv"
PRISM_24Q2_PRIMARY = CACHE / "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv"
CTRPV2 = CACHE / "CTRPv2_CurveCurator_Zenodo23916090.csv"
CCLE_SOURCE = DEPMAP / "ccle_pharmacological" / "CCLE_NP24.2009_Drug_data_2015.02.24.csv"
CCLE_SHA256 = "9dce1a7d4c27627bcb3b5c2e6d14873955aac2906e5d44ad344c265a491404e5"
MODEL_MD5 = "675210d17675f3517b0ce39a3c274f16"
AUDIT_MD5 = {
    BROAD_MODELS: MODEL_MD5,
    BROAD_PROFILES: "7195088a5fc41eddb3f896c6e984a992",
    RNA: "71794802b750ce77c422dad0720a40af",
    PRISM: "e629b9d505ad3d6bf65fde96f1c54bee",
}
AUDIT_INPUTS = (
    *AUDIT_MD5, SANGER_MODELS, SANGER_CRC_MODELS, SANGER_COVERAGE, SANGER_TPM, SANGER_COUNTS,
    GDSC1, GDSC2, PRISM_19Q4_PRIMARY, PRISM_24Q2_PRIMARY, CTRPV2, CCLE_SOURCE,
)
XLSX = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


INPUT_DIR = ROOT / "input_data" / "cell_line_inputs"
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


# Cohort audit

def read_csv(path):
    with open_csv(path) as source:
        return list(csv.DictReader(source))


def numeric(value):
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def canonical_header_index(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as source:
        return set(next(csv.reader(source))[3:])


def verify_audit_sources():
    for path, expected in AUDIT_MD5.items():
        h = hashlib.md5()
        with path.open("rb") as f:
            for block in iter(lambda: f.read(1024 * 1024), b""):
                h.update(block)
        if h.hexdigest() != expected:
            raise ValueError(f"Source checksum mismatch: {path}")


def prism_coverage(cohort):
    curve_counts = Counter()
    auc_counts = Counter()
    ic50_counts = Counter()
    with open_csv(PRISM) as source:
        for row in csv.DictReader(source):
            model_id = row["depmap_id"]
            curve_counts[model_id] += 1
            if model_id in cohort and numeric(row["auc"]):
                auc_counts[model_id] += 1
                if numeric(row["ic50"]):
                    ic50_counts[model_id] += 1
    return curve_counts, auc_counts, ic50_counts


def gdsc_coverage(path, screen, target_sanger):
    curve_counts = Counter()
    ic50_counts = Counter()
    colorectal_ids = set()
    with ZipFile(path) as book, book.open("xl/worksheets/sheet1.xml") as source:
        column_names = None
        for _, row in iterparse(source, events=("end",)):
            if row.tag != XLSX + "row":
                continue
            cells = {}
            for cell in row:
                column = cell.attrib["r"].rstrip("0123456789")
                cells[column] = (
                    cell.findtext(f"{XLSX}is/{XLSX}t") if cell.attrib.get("t") == "inlineStr"
                    else cell.findtext(XLSX + "v")
                )
            if column_names is None:
                column_names = {name: index for index, name in cells.items()}
                model_col = column_names["SANGER_MODEL_ID"]
                ic50_col = column_names["LN_IC50"]
                screen_col = column_names["DATASET"]
                cancer_col = column_names["CANCER_TYPE"]
            elif cells.get(screen_col) == screen:
                sanger_id = cells.get(model_col)
                if sanger_id in target_sanger:
                    curve_counts[sanger_id] += 1
                    if numeric(cells.get(ic50_col)):
                        ic50_counts[sanger_id] += 1
                if sanger_id and cells.get(cancer_col) == "Colorectal Carcinoma":
                    colorectal_ids.add(sanger_id)
            row.clear()
    return curve_counts, ic50_counts, colorectal_ids


def compare_models(models, sanger, cancer, broad_crc, prism_counts, sanger_coverage):
    by_broad = {x["BROAD_ID"]: x for x in sanger if x["BROAD_ID"]}
    patients = {x["PatientID"] for x in cancer if x["PatientID"]}
    fibroblasts = [x for x in models if x["OncotreePrimaryDisease"] == "Non-Cancerous"
                   and x["OncotreeSubtype"] == "Fibroblast, Colorectal"]
    matched_normal = [x for x in models if x["PatientID"] in patients and x["PatientID"] and
                      (x["OncotreePrimaryDisease"] == "Non-Cancerous" or x["OncotreeSubtype"] == "Matched Normal")]
    other_cancer = [x for x in models if x["OncotreeSubtype"] == "High-Grade Neuroendocrine Carcinoma of the Colon and Rectum"]
    categories = {}
    for label, group in [("colorectal_adenocarcinoma", cancer),
                         ("colorectal_fibroblast_non_cancerous", fibroblasts),
                         ("patient_matched_non_cancerous", matched_normal),
                         ("colorectal_neuroendocrine", other_cancer)]:
        for x in group:
            categories.setdefault(x["ModelID"], []).append(label)

    rows = []
    for model in models:
        if model["ModelID"] not in categories:
            continue
        s = by_broad.get(model["ModelID"], {})
        cv = sanger_coverage.get(s.get("model_id", ""), {})
        rows.append({
            "selection_category": " | ".join(categories[model["ModelID"]]),
            **model,
            "sanger_2026_model_id_via_broad_id": s.get("model_id", ""),
            "sanger_2026_cancer_type": s.get("cancer_type", ""),
            "sanger_2026_tissue_status": s.get("tissue_status", ""),
            "rna_available_in_previous_sanger_extraction": cv.get("has_log2_tpm_plus_1", "not checked"),
            "gdsc2_rows_in_previous_sanger_extraction": cv.get("gdsc2_response_rows", "not checked"),
            "prism_19q4_secondary_curve_rows": prism_counts[model["ModelID"]],
        })

    sanger_crc = [x for x in sanger if x["cancer_type"] == "Colorectal Carcinoma" and x["model_type"] == "Cell Line"]
    sanger_ids = {x["BROAD_ID"] for x in sanger_crc if x["BROAD_ID"]}
    summary = {
        "release": "DepMap 24Q4 Public", "model_csv_md5": MODEL_MD5,
        "total_broad_models": len(models), "colorectal_adenocarcinoma_models": len(cancer),
        "colorectal_adenocarcinoma_cell_lines": len(broad_crc),
        "colorectal_adenocarcinoma_other_types": dict(Counter(x["ModelType"] for x in cancer if x["ModelType"] != "Cell Line")),
        "non_cancerous_colorectal_fibroblast_models": len(fibroblasts),
        "other_neuroendocrine_colorectal_models": len(other_cancer),
        "patient_matched_non_cancerous_models": len(matched_normal),
        "sanger_2026_colorectal_cancer_cell_lines": len(sanger_crc),
        "sanger_with_broad_id": len(sanger_ids), "sanger_without_broad_id": sum(not x["BROAD_ID"] for x in sanger_crc),
        "common_cell_lines_by_broad_id": len(broad_crc & sanger_ids),
        "broad_cancer_cell_lines_not_matched_to_sanger_selection_by_broad_id": len(broad_crc - sanger_ids),
        "sanger_cancer_cell_lines_with_broad_id_not_in_broad_cancer_group": len(sanger_ids - broad_crc),
    }
    return rows, summary


def audit_availability(candidates, sanger_models, prism_counts):
    previous_models = read_csv(SANGER_CRC_MODELS)
    previous_sanger_ids = {x["model_id"] for x in previous_models}
    previous_broad_ids = {x["BROAD_ID"] for x in previous_models if x["BROAD_ID"]}
    by_sanger = {x["model_id"]: x for x in sanger_models}
    by_broad = defaultdict(list)
    for model in sanger_models:
        if model["BROAD_ID"]:
            by_broad[model["BROAD_ID"]].append(model["model_id"])

    crosswalk = {}
    for model in candidates:
        broad_id = model["ModelID"]
        proposed = set(by_broad[broad_id])
        if model["SangerModelID"]:
            proposed.add(model["SangerModelID"])
        if len(proposed) == 1:
            sid = next(iter(proposed))
            other_broad = by_sanger.get(sid, {}).get("BROAD_ID", "")
            crosswalk[broad_id] = (sid, "matched" if not other_broad or other_broad == broad_id else "conflict")
        elif proposed:
            crosswalk[broad_id] = ("; ".join(sorted(proposed)), "conflict")
        else:
            crosswalk[broad_id] = ("", "no Sanger ID")

    target_sanger = {sid for sid, status in crosswalk.values() if status == "matched"}
    gdsc_counts, gdsc_ic50_counts, gdsc_crc_ids = gdsc_coverage(GDSC2, "GDSC2", target_sanger)

    profile_counts = Counter(x["ModelID"] for x in read_csv(BROAD_PROFILES) if x["Datatype"].lower() == "rna")
    # In this model-level expression file the first, unquoted-or-quoted CSV
    # field is the ModelID. Read one line at a time without keeping the matrix.
    expression_ids = set()
    with RNA.open(encoding="utf-8-sig", newline="") as f:
        header = f.readline().split(",", 1)[0].strip().strip('"')
        if header not in ("ModelID", ""):
            raise ValueError(f"Unexpected RNA matrix index column: {header!r}")
        for line in f:
            mid = line.split(",", 1)[0].strip().strip('"')
            if not re.fullmatch(r"ACH-\d+", mid):
                raise ValueError(f"Unexpected RNA model ID: {mid!r}")
            if mid in expression_ids:
                raise ValueError(f"Duplicate RNA matrix model ID: {mid}")
            expression_ids.add(mid)

    out = []
    for model in candidates:
        mid = model["ModelID"]
        sid, status = crosswalk[mid]
        n_gdsc = gdsc_counts[sid] if status == "matched" else None
        n_prism = prism_counts[mid]
        has_rna = mid in expression_ids
        out.append({
            "selection_category": model["selection_category"], "depmap_model_id": mid,
            "model_name": model["CellLineName"], "model_type": model["ModelType"],
            "broad_patient_id": model["PatientID"], "broad_primary_disease": model["OncotreePrimaryDisease"],
            "broad_subtype": model["OncotreeSubtype"], "sanger_model_id": sid,
            "sanger_id_mapping_status": status, "sanger_2026_cancer_type": model["sanger_2026_cancer_type"],
            "in_previous_sanger_cancer_selection": mid in previous_broad_ids or (status == "matched" and sid in previous_sanger_ids),
            "rna_profile_count_24q4": profile_counts[mid], "rna_expression_model_row_24q4": has_rna,
            "gdsc2_curve_rows_2023": n_gdsc if n_gdsc is not None else "not matched",
            "prism_19q4_secondary_curve_rows": n_prism,
            "rna_and_gdsc2": has_rna and n_gdsc is not None and n_gdsc > 0,
            "rna_and_prism": has_rna and n_prism > 0,
            "rna_and_either_screen": has_rna and ((n_gdsc is not None and n_gdsc > 0) or n_prism > 0),
            "rna_and_both_screens": has_rna and n_gdsc is not None and n_gdsc > 0 and n_prism > 0,
        })
    categories = sorted({x["selection_category"] for x in out})
    summary = {}
    for category in categories:
        subset = [x for x in out if x["selection_category"] == category]
        summary[category] = {"models": len(subset), "rna": sum(x["rna_expression_model_row_24q4"] for x in subset),
                             "gdsc2": sum(isinstance(x["gdsc2_curve_rows_2023"], int) and x["gdsc2_curve_rows_2023"] > 0 for x in subset),
                             "gdsc2_not_matched": sum(x["sanger_id_mapping_status"] != "matched" for x in subset),
                             "prism": sum(x["prism_19q4_secondary_curve_rows"] > 0 for x in subset),
                             "rna_and_either": sum(x["rna_and_either_screen"] for x in subset),
                             "rna_and_both": sum(x["rna_and_both_screens"] for x in subset)}
    mapped_sanger = {sid for sid, status in crosswalk.values() if status == "matched"}
    summary["gdsc2_colorectal_models_outside_candidate_crosswalk"] = sorted(gdsc_crc_ids - mapped_sanger)
    extra_crc = [x for x in out if x["selection_category"] == "colorectal_adenocarcinoma" and
                 x["model_type"] == "Cell Line" and not x["in_previous_sanger_cancer_selection"]]
    summary["additional_broad_crc_cell_lines_not_in_previous_sanger_selection"] = {
        "models": len(extra_crc), "rna": sum(x["rna_expression_model_row_24q4"] for x in extra_crc),
        "gdsc2": sum(isinstance(x["gdsc2_curve_rows_2023"], int) and x["gdsc2_curve_rows_2023"] > 0 for x in extra_crc),
        "gdsc2_not_matched": sum(x["sanger_id_mapping_status"] != "matched" for x in extra_crc),
        "prism": sum(x["prism_19q4_secondary_curve_rows"] > 0 for x in extra_crc),
        "rna_and_either": sum(x["rna_and_either_screen"] for x in extra_crc),
        "rna_and_both": sum(x["rna_and_both_screens"] for x in extra_crc),
    }
    print(json.dumps(summary, indent=2))
    return out, gdsc_ic50_counts


def normalize_cell_line_name(value):
    return re.sub(r"[^A-Z0-9]", "", value.upper())


def audit_ccle(models, availability, sanger_coverage):
    if hashlib.sha256(CCLE_SOURCE.read_bytes()).hexdigest() != CCLE_SHA256:
        raise ValueError(f"CCLE source checksum mismatch: {CCLE_SOURCE}")
    drug_rows = read_csv(CCLE_SOURCE)
    availability_by_model = {row["depmap_model_id"]: row for row in availability}
    exact, names = defaultdict(list), defaultdict(list)
    for model in models:
        if model["CCLEName"]:
            exact[model["CCLEName"].strip().upper()].append(model)
        for name in {normalize_cell_line_name(model["CellLineName"]), normalize_cell_line_name(model["StrippedCellLineName"])} - {""}:
            names[name].append(model)
    identifiers = {}
    for row in drug_rows:
        label = row["CCLE Cell Line Name"].strip()
        if label in identifiers and identifiers[label] != row["Primary Cell Line Name"].strip():
            raise ValueError(f"Conflicting primary names for {label}")
        identifiers[label] = row["Primary Cell Line Name"].strip()
    counts = Counter(row["CCLE Cell Line Name"].strip() for row in drug_rows)
    matched, unmatched = [], []
    for label, primary in identifiers.items():
        choices = exact.get(label.upper(), [])
        method = "exact CCLEName"
        if not choices:
            choices = names.get(normalize_cell_line_name(primary), [])
            method = "unique normalized primary name"
        if len(choices) != 1:
            unmatched.append({"ccle_cell_line_name": label, "primary_name": primary,
                              "candidate_count": len(choices), "response_rows": counts[label]})
            continue
        model = choices[0]
        if model["OncotreePrimaryDisease"] != "Colorectal Adenocarcinoma" or model["ModelType"] != "Cell Line":
            continue
        mid, sid = model["ModelID"], model["SangerModelID"]
        availability_row = availability_by_model.get(mid)
        if availability_row is None:
            raise ValueError(f"Broad candidate missing from availability audit: {mid}")
        merged_rna = sanger_coverage.get(sid, {}).get("has_log2_tpm_plus_1", "not in previous selection")
        broad_rna = availability_row["rna_expression_model_row_24q4"]
        matched.append({
            "ccle_cell_line_name": label, "model_name": model["CellLineName"],
            "depmap_model_id": mid, "sanger_model_id": sid, "broad_patient_id": model["PatientID"],
            "identifier_match_method": method, "ccle_response_rows": counts[label],
            "broad_24q4_rna_expression": broad_rna, "previous_sanger_merged_rna": merged_rna,
            "rna_in_either_checked_table": broad_rna or merged_rna == "True",
            "gdsc2_2023_response_rows": availability_row["gdsc2_curve_rows_2023"],
            "prism_19q4_secondary_curve_rows": availability_row["prism_19q4_secondary_curve_rows"],
        })
    matched.sort(key=lambda x: x["model_name"].casefold())
    if len({x["depmap_model_id"] for x in matched}) != len(matched):
        raise ValueError("Multiple CCLE labels map to the same selected model; review before counting.")
    selected_labels = {x["ccle_cell_line_name"] for x in matched}
    selected_drugs = {x["Compound"] for x in drug_rows if x["CCLE Cell Line Name"].strip() in selected_labels}
    summary = {
        "source_ccle_drug_rows": len(drug_rows), "source_ccle_labels": len(identifiers),
        "unmatched_or_ambiguous_ccle_labels": len(unmatched), "colorectal_models": len(matched),
        "colorectal_distinct_broad_patient_ids": len({x["broad_patient_id"] for x in matched if x["broad_patient_id"]}),
        "colorectal_response_rows": sum(x["ccle_response_rows"] for x in matched),
        "colorectal_unique_compound_names": len(selected_drugs),
        "rna_broad_24q4": sum(x["broad_24q4_rna_expression"] for x in matched),
        "rna_previous_sanger_merged": sum(x["previous_sanger_merged_rna"] == "True" for x in matched),
        "rna_in_either_checked_table": sum(x["rna_in_either_checked_table"] for x in matched),
        "gdsc2_response_models": sum(isinstance(x["gdsc2_2023_response_rows"], int) and x["gdsc2_2023_response_rows"] > 0 for x in matched),
        "prism_secondary_response_models": sum(x["prism_19q4_secondary_curve_rows"] > 0 for x in matched),
        "note": "Unique normalized names are candidate links requiring review. Missing coverage in one RNA release does not establish absence in other releases.",
    }
    print(json.dumps(summary, indent=2))
    return drug_rows, matched


def audit_drug_screens(all_broad, cohort, availability, gdsc2_ic50, prism_auc, prism_ic50,
                       ccle_drug_rows, ccle_matches):
    audit = {row["depmap_model_id"]: row for row in availability}
    sanger_map = {
        audit[i]["sanger_model_id"]: i for i in cohort
        if audit[i]["sanger_id_mapping_status"] == "matched"
    }
    assert len(sanger_map) == sum(
        audit[i]["sanger_id_mapping_status"] == "matched" for i in cohort
    )
    rna = canonical_header_index(SANGER_TPM)
    rna &= canonical_header_index(SANGER_COUNTS)
    has_rna = {
        i for i in cohort if audit[i]["rna_expression_model_row_24q4"]
        or audit[i]["sanger_model_id"] in rna
    }
    assert len(has_rna) == 90

    _, gdsc1_ic50, _ = gdsc_coverage(
        GDSC1, "GDSC1", sanger_map
    )
    screens = {
        "gdsc2": Counter({sanger_map[sid]: n for sid, n in gdsc2_ic50.items() if sid in sanger_map}),
        "gdsc1": Counter({sanger_map[sid]: n for sid, n in gdsc1_ic50.items()}),
    }
    print("GDSC2 models:", len(screens["gdsc2"]), flush=True)
    print("GDSC1 models:", len(screens["gdsc1"]), flush=True)

    by_ccle = defaultdict(set)
    for row in all_broad:
        if row["CCLEName"]:
            by_ccle[row["CCLEName"].casefold()].add(row["ModelID"])
    for row in ccle_matches:
        by_ccle[row["ccle_cell_line_name"].casefold()].add(row["depmap_model_id"])
    screens["ccle_legacy"] = Counter()
    for row in ccle_drug_rows:
        mapping = by_ccle[row["CCLE Cell Line Name"].casefold()]
        if len(mapping) == 1:
            model = next(iter(mapping))
            if model in cohort and numeric(row["IC50 (uM)"]):
                screens["ccle_legacy"][model] += 1

    screens["prism_19q4_secondary"] = prism_auc

    screens["prism_19q4_primary"] = Counter()
    with open_csv(PRISM_19Q4_PRIMARY) as source:
        rows = csv.reader(source)
        header = next(rows)
        assert header[0] == "" and header[1].startswith("BRD-")
        for row in rows:
            if row[0] in cohort:
                count = sum(numeric(part) for part in row[1:])
                if count:
                    screens["prism_19q4_primary"][row[0]] = count

    screens["prism_24q2_primary"] = Counter()
    with open_csv(PRISM_24Q2_PRIMARY) as source:
        rows = csv.reader(source)
        header = next(rows)
        assert header[0] == "" and header[1].startswith("ACH-")
        model_columns = [(i, model) for i, model in enumerate(header) if model in cohort]
        assert len(model_columns) == len({model for _, model in model_columns})
        for row in rows:
            assert len(row) == len(header)
            for index, model in model_columns:
                if numeric(row[index]):
                    screens["prism_24q2_primary"][model] += 1

    rrid_map = defaultdict(set)
    for row in all_broad:
        if row["RRID"]:
            rrid_map[row["RRID"].strip().upper()].add(row["ModelID"])
    screens["ctrpv2_refit"] = Counter()
    ctrp_numeric_ic50 = Counter()
    with open_csv(CTRPV2) as source:
        for row in csv.DictReader(source):
            mapping = rrid_map[row["cellosaurus_id"].strip().upper()]
            if len(mapping) != 1:
                continue
            model = next(iter(mapping))
            if model in cohort and numeric(row["AUC_curvecurator"]):
                screens["ctrpv2_refit"][model] += 1
                if numeric(row["LN_IC50_curvecurator"]):
                    ctrp_numeric_ic50[model] += 1

    seen = set.union(*(set(counts) for counts in screens.values()))
    dose_response = set.union(*(set(counts) for name, counts in screens.items()
                                  if not name.endswith("_primary")))
    numeric_ic50 = (
        set(screens["gdsc2"]) | set(screens["gdsc1"]) | set(screens["ccle_legacy"])
        | set(prism_ic50) | set(ctrp_numeric_ic50)
    )
    print("Screen coverage", {name: len(counts) for name, counts in screens.items()})
    print("Overall with any", len(seen), "dose response", len(dose_response))
    print("Of 90 RNA models with any", len(seen & has_rna),
          "dose response", len(dose_response & has_rna), "numeric IC50", len(numeric_ic50 & has_rna))
    print("Only primary", [cohort[i]["CellLineName"] for i in sorted(seen - dose_response)])
    print("Missing all", [cohort[i]["CellLineName"] for i in sorted(cohort.keys() - seen)])

    # Match the field types used for coverage rows in SQLite.
    return [
        {
            "depmap_model_id": model,
            "cell_line_name": row["CellLineName"],
            "sanger_model_id": audit[model]["sanger_model_id"],
            "cellosaurus_id": row["RRID"],
            "sanger_mapping_status": audit[model]["sanger_id_mapping_status"],
            "has_rna_in_either_checked_source": str(model in has_rna),
            "gdsc2_numeric_ln_ic50_rows": str(screens["gdsc2"][model]),
            "gdsc1_numeric_ln_ic50_rows": str(screens["gdsc1"][model]),
            "ccle_numeric_ic50_rows": str(screens["ccle_legacy"][model]),
            "prism_19q4_secondary_auc_rows": str(screens["prism_19q4_secondary"][model]),
            "prism_19q4_primary_viability_values": str(screens["prism_19q4_primary"][model]),
            "ctrpv2_refit_auc_rows": str(screens["ctrpv2_refit"][model]),
            "prism_19q4_secondary_numeric_ic50_rows": str(prism_ic50[model]),
            "ctrpv2_refit_numeric_ln_ic50_rows": str(ctrp_numeric_ic50[model]),
            "prism_24q2_primary_viability_values": str(screens["prism_24q2_primary"][model]),
            "has_any_response_in_checked_screens": str(model in seen),
            "has_dose_response_in_checked_screens": str(model in dose_response),
        }
        for model, row in cohort.items()
    ]


def audit_cohort():
    verify_audit_sources()
    models = read_csv(BROAD_MODELS)
    sanger = read_csv(SANGER_MODELS)
    sanger_coverage = {row["sanger_model_id"]: row for row in read_csv(SANGER_COVERAGE)}
    cancer = [row for row in models if row["OncotreePrimaryDisease"] == "Colorectal Adenocarcinoma"]
    cohort = {row["ModelID"]: row for row in cancer if row["ModelType"] == "Cell Line"}
    if len(cohort) != 95:
        raise ValueError(f"Expected 95 Broad 24Q4 colorectal cell lines, found {len(cohort)}.")
    prism_counts, prism_auc, prism_ic50 = prism_coverage(cohort)
    candidates, summary = compare_models(models, sanger, cancer, cohort.keys(), prism_counts, sanger_coverage)
    availability, gdsc2_ic50 = audit_availability(candidates, sanger, prism_counts)
    drug_rows, ccle_matches = audit_ccle(models, availability, sanger_coverage)
    coverage = audit_drug_screens(models, cohort, availability, gdsc2_ic50, prism_auc, prism_ic50,
                                  drug_rows, ccle_matches)
    return {CATALOG_REPORT: summary, COVERAGE_REPORT: coverage}


# SQLite import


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


def build_snapshot(input_dir=INPUT_DIR, output=DATABASE, audit_dir=COHORT_AUDIT_DIR, *, reports=None):
    input_paths = [input_dir / name for name in (MODELS_CSV, EXPRESSION_CSV, RESPONSES_CSV)]
    if reports is None:
        input_paths.append(audit_dir / COHORT_AUDIT_FILE)
        reports = read_cohort_reports(audit_dir)
    else:
        input_paths.extend(AUDIT_INPUTS)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="cell-lines-build-", dir=output.parent) as staging:
        snapshot = Path(staging) / output.name
        with closing(sqlite3.connect(snapshot)) as db:
            db.row_factory = sqlite3.Row
            db.execute("PRAGMA foreign_keys = ON")
            db.executescript(SCHEMA)
            with db:
                for path in input_paths:
                    with path.open("rb") as source:
                        digest = hashlib.file_digest(source, "sha256").hexdigest()
                    db.execute("INSERT INTO snapshot_sources VALUES (?, ?)", (path.name, digest))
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
    audit_mode = parser.add_mutually_exclusive_group()
    audit_mode.add_argument("--use-saved-audit", action="store_true",
                            help="Use cohort_audit.json alongside the curated CSVs (default).")
    audit_mode.add_argument("--refresh-audit", dest="use_saved_audit", action="store_false",
                            help="Rerun the cohort audit from the archived DepMap sources.")
    parser.set_defaults(use_saved_audit=True)
    parser.add_argument("--output", type=Path, default=DATABASE, help="Path for the cell-line database.")
    args = parser.parse_args()
    reports = None if args.use_saved_audit else audit_cohort()
    build_snapshot(output=args.output, reports=reports)


if __name__ == "__main__":
    main()
