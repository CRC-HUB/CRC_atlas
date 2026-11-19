"""Regenerate the Broad DepMap 24Q4 colorectal cohort audit from saved inputs."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from xml.etree.ElementTree import iterparse
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parent
DEP = ROOT.parent
SANGER = DEP / "sanger_crc_rnaseq"
CACHE = ROOT / ".source_cache"
RNA = ROOT / "OmicsExpressionProteinCodingGenesTPMLogp1.csv"
PRISM = SANGER / "prism_comparison/secondary-screen-dose-response-curve-parameters.csv"
GDSC2 = SANGER / ".source_cache/GDSC2_fitted_dose_response_27Oct23.xlsx"
MODEL_MD5 = "675210d17675f3517b0ce39a3c274f16"
FILES = {
    ROOT / "Model.csv": MODEL_MD5,
    ROOT / "OmicsProfiles.csv": "7195088a5fc41eddb3f896c6e984a992",
    RNA: "71794802b750ce77c422dad0720a40af",
    PRISM: "e629b9d505ad3d6bf65fde96f1c54bee",
}
OUTPUTS = (
    "broad_colorectal_model_candidates.csv",
    "comparison_summary.json",
    "broad_models_rna_drug_availability.csv",
    "availability_summary.json",
    "broad_95_colorectal_drug_screen_coverage.csv",
)
XLSX = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def open_csv(path):
    return path.open(encoding="utf-8-sig", newline="")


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


def verify():
    for path, expected in FILES.items():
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


def compare_models(models, sanger, cancer, broad_crc, prism_counts, output_dir):
    coverage = {x["sanger_model_id"]: x for x in read_csv(SANGER / "results/all_crc/cell_line_coverage.csv")}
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
        cv = coverage.get(s.get("model_id", ""), {})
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

    output = output_dir / "broad_colorectal_model_candidates.csv"
    with output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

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
    (output_dir / "comparison_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print("Generated:", output.name)
    return rows


def audit_availability(candidates, sanger_models, prism_counts, output_dir):
    previous_models = read_csv(SANGER / "colorectal_models.csv")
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

    profile_counts = Counter(x["ModelID"] for x in read_csv(ROOT / "OmicsProfiles.csv") if x["Datatype"].lower() == "rna")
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
    output = output_dir / "broad_models_rna_drug_availability.csv"
    with output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)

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
    (output_dir / "availability_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print("Generated:", output.name)
    return out, gdsc_ic50_counts


def audit_drug_screens(all_broad, cohort, availability, gdsc2_ic50, prism_auc, prism_ic50, output_dir):
    audit = {row["depmap_model_id"]: row for row in availability}
    sanger_map = {
        audit[i]["sanger_model_id"]: i for i in cohort
        if audit[i]["sanger_id_mapping_status"] == "matched"
    }
    assert len(sanger_map) == sum(
        audit[i]["sanger_id_mapping_status"] == "matched" for i in cohort
    )
    rna = canonical_header_index(SANGER / "results/all_crc/crc_rsem_tpm.csv.gz")
    rna &= canonical_header_index(SANGER / "results/all_crc/crc_rsem_expected_count.csv.gz")
    has_rna = {
        i for i in cohort if audit[i]["rna_expression_model_row_24q4"]
        or audit[i]["sanger_model_id"] in rna
    }
    assert len(has_rna) == 90

    _, gdsc1_ic50, _ = gdsc_coverage(
        CACHE / "GDSC1_fitted_dose_response_27Oct23.xlsx", "GDSC1", sanger_map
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
    for row in read_csv(DEP / "ccle_pharmacological/ccle_colorectal_model_coverage.csv"):
        by_ccle[row["ccle_cell_line_name"].casefold()].add(row["depmap_model_id"])
    screens["ccle_legacy"] = Counter()
    ccle_file = "CCLE_NP24.2009_Drug_data_2015.02.24.csv"
    for row in read_csv(DEP / "ccle_pharmacological" / ccle_file):
        mapping = by_ccle[row["CCLE Cell Line Name"].casefold()]
        if len(mapping) == 1:
            model = next(iter(mapping))
            if model in cohort and numeric(row["IC50 (uM)"]):
                screens["ccle_legacy"][model] += 1

    screens["prism_19q4_secondary"] = prism_auc

    screens["prism_19q4_primary"] = Counter()
    with open_csv(CACHE / "prism_19q4_primary_logfoldchange.csv") as source:
        rows = csv.reader(source)
        header = next(rows)
        assert header[0] == "" and header[1].startswith("BRD-")
        for row in rows:
            if row[0] in cohort:
                count = sum(numeric(part) for part in row[1:])
                if count:
                    screens["prism_19q4_primary"][row[0]] = count

    screens["prism_24q2_primary"] = Counter()
    prism_24q2_file = "Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv"
    with open_csv(CACHE / prism_24q2_file) as source:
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
    with open_csv(CACHE / "CTRPv2_CurveCurator_Zenodo23916090.csv") as source:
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

    output = output_dir / "broad_95_colorectal_drug_screen_coverage.csv"
    with output.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "depmap_model_id", "cell_line_name", "sanger_model_id", "cellosaurus_id",
            "sanger_mapping_status", "has_rna_in_either_checked_source",
            "gdsc2_numeric_ln_ic50_rows", "gdsc1_numeric_ln_ic50_rows",
            "ccle_numeric_ic50_rows", "prism_19q4_secondary_auc_rows",
            "prism_19q4_primary_viability_values", "ctrpv2_refit_auc_rows",
            "prism_19q4_secondary_numeric_ic50_rows", "ctrpv2_refit_numeric_ln_ic50_rows",
            "prism_24q2_primary_viability_values",
            "has_any_response_in_checked_screens", "has_dose_response_in_checked_screens",
        ])
        for model, row in cohort.items():
            writer.writerow([
                model, row["CellLineName"], audit[model]["sanger_model_id"], row["RRID"],
                audit[model]["sanger_id_mapping_status"], model in has_rna,
                screens["gdsc2"][model], screens["gdsc1"][model], screens["ccle_legacy"][model],
                screens["prism_19q4_secondary"][model], screens["prism_19q4_primary"][model],
                screens["ctrpv2_refit"][model], prism_ic50[model], ctrp_numeric_ic50[model],
                screens["prism_24q2_primary"][model],
                model in seen, model in dose_response,
            ])
    print("Generated:", output.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT,
                        help="Where to write the audit reports (default: this script's folder).")
    args = parser.parse_args()

    verify()
    models = read_csv(ROOT / "Model.csv")
    sanger = read_csv(SANGER / "model_list_20261013.csv")
    cancer = [row for row in models if row["OncotreePrimaryDisease"] == "Colorectal Adenocarcinoma"]
    cohort = {row["ModelID"]: row for row in cancer if row["ModelType"] == "Cell Line"}
    if len(cohort) != 95:
        raise ValueError(f"Expected 95 Broad 24Q4 colorectal cell lines, found {len(cohort)}.")
    prism_counts, prism_auc, prism_ic50 = prism_coverage(cohort)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    # Publish the reports only after all audit stages succeed.
    with TemporaryDirectory(dir=args.output_dir) as temp:
        staged = Path(temp)
        candidates = compare_models(models, sanger, cancer, cohort.keys(), prism_counts, staged)
        availability, gdsc2_ic50 = audit_availability(candidates, sanger, prism_counts, staged)
        audit_drug_screens(models, cohort, availability, gdsc2_ic50, prism_auc, prism_ic50, staged)
        for name in OUTPUTS:
            (staged / name).replace(args.output_dir / name)
    print(f"Saved {len(OUTPUTS)} audit reports to {args.output_dir.resolve()}")


if __name__ == "__main__":
    main()
