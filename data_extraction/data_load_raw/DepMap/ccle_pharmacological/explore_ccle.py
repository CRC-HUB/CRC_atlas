"""Inspect Broad's legacy CCLE pharmacological data for colorectal models.

No RNA or drug response source records are modified. Exact CCLE identifiers
are preferred; a unique normalized primary name is only a candidate crosswalk.
"""
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MODEL = ROOT.parent / "broad_depmap_24Q4"
SANGER = ROOT.parent / "sanger_crc_rnaseq"
SOURCE = ROOT / "CCLE_NP24.2009_Drug_data_2015.02.24.csv"
EXPECTED_SHA256 = "9dce1a7d4c27627bcb3b5c2e6d14873955aac2906e5d44ad344c265a491404e5"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def normalize(value):
    return re.sub(r"[^A-Z0-9]", "", value.upper())


def save(path, items):
    if not items:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(items[0]))
        writer.writeheader()
        writer.writerows(items)


def main():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != EXPECTED_SHA256:
        raise ValueError("CCLE file does not match the recorded downloaded file hash.")
    drug_rows = read(SOURCE)
    models = read(MODEL / "Model.csv")
    avail = {x["depmap_model_id"]: x for x in read(MODEL / "broad_models_rna_drug_availability.csv")}
    sanger = {x["sanger_model_id"]: x for x in read(SANGER / "results/all_crc/cell_line_coverage.csv")}
    exact, names = defaultdict(list), defaultdict(list)
    for model in models:
        if model["CCLEName"]:
            exact[model["CCLEName"].strip().upper()].append(model)
        for name in {normalize(model["CellLineName"]), normalize(model["StrippedCellLineName"])} - {""}:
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
            choices = names.get(normalize(primary), [])
            method = "unique normalized primary name"
        if len(choices) != 1:
            unmatched.append({"ccle_cell_line_name": label, "primary_name": primary,
                              "candidate_count": len(choices), "response_rows": counts[label]})
            continue
        model = choices[0]
        if model["OncotreePrimaryDisease"] != "Colorectal Adenocarcinoma" or model["ModelType"] != "Cell Line":
            continue
        mid, sid = model["ModelID"], model["SangerModelID"]
        a, c = avail.get(mid, {}), sanger.get(sid, {})
        if not a:
            raise ValueError(f"Broad candidate missing from availability audit: {mid}")
        merged_rna = c.get("has_log2_tpm_plus_1", "not in previous selection")
        broad_rna = a["rna_expression_model_row_24q4"]
        matched.append({
            "ccle_cell_line_name": label, "model_name": model["CellLineName"],
            "depmap_model_id": mid, "sanger_model_id": sid, "broad_patient_id": model["PatientID"],
            "identifier_match_method": method, "ccle_response_rows": counts[label],
            "broad_24q4_rna_expression": broad_rna, "previous_sanger_merged_rna": merged_rna,
            "rna_in_either_checked_table": broad_rna == "True" or merged_rna == "True",
            "gdsc2_2023_response_rows": a["gdsc2_curve_rows_2023"],
            "prism_19q4_secondary_curve_rows": a["prism_19q4_secondary_curve_rows"],
        })
    matched.sort(key=lambda x: x["model_name"].casefold())
    if len({x["depmap_model_id"] for x in matched}) != len(matched):
        raise ValueError("Multiple CCLE labels map to the same selected model; review before counting.")
    save(ROOT / "ccle_colorectal_model_coverage.csv", matched)
    save(ROOT / "ccle_unmatched_or_ambiguous_model_names.csv", unmatched)
    selected_labels = {x["ccle_cell_line_name"] for x in matched}
    selected_drugs = {x["Compound"] for x in drug_rows if x["CCLE Cell Line Name"].strip() in selected_labels}
    summary = {
        "source_ccle_drug_rows": len(drug_rows), "source_ccle_labels": len(identifiers),
        "unmatched_or_ambiguous_ccle_labels": len(unmatched), "colorectal_models": len(matched),
        "colorectal_distinct_broad_patient_ids": len({x["broad_patient_id"] for x in matched if x["broad_patient_id"]}),
        "colorectal_response_rows": sum(x["ccle_response_rows"] for x in matched),
        "colorectal_unique_compound_names": len(selected_drugs),
        "rna_broad_24q4": sum(x["broad_24q4_rna_expression"] == "True" for x in matched),
        "rna_previous_sanger_merged": sum(x["previous_sanger_merged_rna"] == "True" for x in matched),
        "rna_in_either_checked_table": sum(x["rna_in_either_checked_table"] for x in matched),
        "gdsc2_response_models": sum(x["gdsc2_2023_response_rows"].isdigit() and int(x["gdsc2_2023_response_rows"]) > 0 for x in matched),
        "prism_secondary_response_models": sum(int(x["prism_19q4_secondary_curve_rows"]) > 0 for x in matched),
        "note": "Unique normalized names are candidate links requiring review. Missing coverage in one RNA release does not establish absence in other releases.",
    }
    (ROOT / "exploration_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
