"""Compare local Sanger colorectal models with official PRISM 19Q4 data.

Run with Python 3 from this folder. Source PRISM files are verified against
the official Figshare 9393293 manifest. Drug-name matches are candidates,
not confirmed chemical identities; raw assay values are never averaged.
"""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PARENT = ROOT.parent
EXPECTED = {
    "secondary-screen-cell-line-info.csv": "6737b4aa9fd85404fd2f0cf825b037e4",
    "secondary-screen-readme.txt": "421d0bbadec381adc0d7981ee7e16bd7",
    "secondary-screen-dose-response-curve-parameters.csv": "e629b9d505ad3d6bf65fde96f1c54bee",
    "secondary-screen-replicate-collapsed-treatment-info.csv": "54765b3639f91cede751378d694e3583",
}


def verify_sources():
    for name, expected in EXPECTED.items():
        digest = hashlib.md5()
        with (ROOT / name).open("rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                digest.update(chunk)
        if digest.hexdigest() != expected:
            raise ValueError(f"Official source checksum mismatch: {name}")


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=fields)
        out.writeheader()
        out.writerows(rows)


def drug_name(name):
    # Exact name apart from capitalization and whitespace. Do not guess salts,
    # aliases, molecular identity, or combine duplicate compounds.
    return " ".join((name or "").casefold().split())


def main():
    verify_sources()
    models = read_csv(PARENT / "colorectal_models.csv")
    coverage = {r["sanger_model_id"]: r for r in read_csv(PARENT / "results/all_crc/cell_line_coverage.csv")}
    by_broad = {}
    for model in models:
        broad_id = model["BROAD_ID"].strip()
        if broad_id:
            if broad_id in by_broad:
                raise ValueError(f"Ambiguous Broad ID in selected models: {broad_id}")
            by_broad[broad_id] = model

    with (ROOT / "secondary-screen-dose-response-curve-parameters.csv").open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        prism_fields = reader.fieldnames
        prism = [r for r in reader if r["depmap_id"] in by_broad]
    counts = Counter(r["depmap_id"] for r in prism)
    prism_with_model = []
    for row in prism:
        model = by_broad[row["depmap_id"]]
        prism_with_model.append({"sanger_model_id": model["model_id"], "patient_id": model["patient_id"], **row})
    write_csv(ROOT / "prism_crc_curve_parameters.csv", ["sanger_model_id", "patient_id", *prism_fields], prism_with_model)

    model_rows = []
    for model in models:
        cv = coverage[model["model_id"]]
        model_rows.append({
            "sanger_model_id": model["model_id"], "cell_line_name": model["model_name"],
            "patient_id": model["patient_id"], "depmap_id": model["BROAD_ID"],
            "msi_status": model["msi_status"], "prism_response_rows": counts[model["BROAD_ID"]],
            "has_rna_tpm": cv["has_log2_tpm_plus_1"], "has_rna_expected_counts": cv["has_expected_counts"],
            "gdsc2_response_rows": cv["gdsc2_response_rows"],
        })
    write_csv(ROOT / "prism_model_coverage.csv", list(model_rows[0]), model_rows)

    gdsc = read_csv(PARENT / "results/all_crc/gdsc2_drug_response.csv")
    by_model_drug = defaultdict(list)
    for row in gdsc:
        key = (row["SANGER_MODEL_ID"], drug_name(row["DRUG_NAME"]))
        if key[1]:
            by_model_drug[key].append(row)
    comparisons = []
    for row in prism_with_model:
        key = (row["sanger_model_id"], drug_name(row["name"]))
        for g in by_model_drug.get(key, []):
            comparisons.append({
                "sanger_model_id": row["sanger_model_id"], "patient_id": row["patient_id"],
                "depmap_id": row["depmap_id"], "cell_line_name": g["CELL_LINE_NAME"],
                "gdsc_drug_name": g["DRUG_NAME"], "gdsc_drug_id": g["DRUG_ID"],
                "prism_drug_name": row["name"], "prism_broad_id": row["broad_id"],
                "prism_screen_id": row["screen_id"], "prism_passed_str": row["passed_str_profiling"],
                "gdsc_auc": g["AUC"], "prism_auc": row["auc"],
                "gdsc_ln_ic50": g["LN_IC50"], "prism_ic50": row["ic50"],
                "gdsc_min_conc": g["MIN_CONC"], "gdsc_max_conc": g["MAX_CONC"],
                "prism_r2": row["r2"], "prism_ec50": row["ec50"],
            })
    comparison_fields = ["sanger_model_id", "patient_id", "depmap_id", "cell_line_name",
                         "gdsc_drug_name", "gdsc_drug_id", "prism_drug_name", "prism_broad_id",
                         "prism_screen_id", "prism_passed_str", "gdsc_auc", "prism_auc",
                         "gdsc_ln_ic50", "prism_ic50", "gdsc_min_conc", "gdsc_max_conc",
                         "prism_r2", "prism_ec50"]
    write_csv(ROOT / "prism_gdsc2_shared_name_candidates.csv", comparison_fields, comparisons)

    prism_models = {r["sanger_model_id"] for r in prism_with_model}
    gdsc_models = {r["SANGER_MODEL_ID"] for r in gdsc}
    paired_rna = {mid for mid, row in coverage.items() if row["has_both_expression_matrices_and_gdsc2"] == "True"}
    both = prism_models & paired_rna
    patients = {m["patient_id"] for m in models if m["model_id"] in both and m["patient_id"]}
    prism_patient_models = defaultdict(list)
    gdsc_patient_models = defaultdict(list)
    for model in models:
        patient = model["patient_id"].strip()
        if not patient or patient.upper() in ("NA", "N/A", "UNKNOWN"):
            continue
        if model["model_id"] in prism_models:
            prism_patient_models[patient].append(model)
        if model["model_id"] in paired_rna:
            gdsc_patient_models[patient].append(model)
    patient_links = []
    for patient in sorted(prism_patient_models.keys() & gdsc_patient_models.keys()):
        for pm in prism_patient_models[patient]:
            for gm in gdsc_patient_models[patient]:
                patient_links.append({"patient_id": patient, "prism_model_id": pm["model_id"],
                                      "prism_model_name": pm["model_name"],
                                      "gdsc2_model_id": gm["model_id"], "gdsc2_model_name": gm["model_name"],
                                      "same_model": pm["model_id"] == gm["model_id"]})
    write_csv(ROOT / "patient_id_overlaps.csv", ["patient_id", "prism_model_id", "prism_model_name",
              "gdsc2_model_id", "gdsc2_model_name", "same_model"], patient_links)
    summary = {
        "colorectal_models": len(models), "models_with_prism_curve_records": len(prism_models),
        "models_with_gdsc2_records": len(gdsc_models), "models_with_prism_gdsc2_and_both_rna_matrices": len(both),
        "patient_ids_of_same_model_overlap": len(patients),
        "patient_ids_shared_across_assays_including_different_models": len(prism_patient_models.keys() & gdsc_patient_models.keys()),
        "prism_models_with_patient_in_gdsc2_including_different_models": len({r["prism_model_id"] for r in patient_links}),
        "prism_colorectal_curve_rows": len(prism),
        "candidate_shared_name_rows": len(comparisons),
        "candidate_shared_name_model_drug_pairs": len({(r["sanger_model_id"], drug_name(r["gdsc_drug_name"])) for r in comparisons}),
        "candidate_shared_name_drugs": len({drug_name(r["gdsc_drug_name"]) for r in comparisons}),
        "candidate_pairs_with_prism_ic50": sum(r["prism_ic50"] not in ("", "NA", "NaN") for r in comparisons),
        "note": "Same-name compounds are candidate matches, not verified chemical identities. AUCs and IC50s use different assay and fitting conditions; do not treat raw AUC differences as biological effects.",
    }
    (ROOT / "comparison_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
