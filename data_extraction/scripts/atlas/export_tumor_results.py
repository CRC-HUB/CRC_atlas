"""Package the saved inference, ssGSEA, and association CSVs for the atlas."""
import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
APP = ROOT / "app"
OUTPUTS = ROOT / "data_load_raw/Models/outputs"
RESULTS = OUTPUTS / "tumor_drug_response_crc_1000"


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def export():
    predictions = read_rows(RESULTS / "predicted_ln_ic50_crc_1000.csv")
    scores = read_rows(OUTPUTS / "ssgsea_crc_1000/ssgsea_hallmark_crc_1000.csv")
    tests = read_rows(RESULTS / "hallmark_drug_associations.csv")
    pathways = sorted(key for key in scores[0] if key != "gsm")
    drugs = sorted(key for key in predictions[0] if key not in {"gsm", "gse"})
    studies = sorted({row["gse"] for row in predictions}, key=lambda key: int(key[3:]))
    scores_by_id = {row["gsm"]: row for row in scores}
    ids = {row["gsm"] for row in predictions}
    if ids != scores_by_id.keys() or len(ids) != len(predictions) or len(ids) != len(scores):
        raise ValueError("Predictions and pathway scores require the same unique GSM IDs")
    samples = [
        dict(gsm=row["gsm"], gse=row["gse"], predictions=[float(row[d]) for d in drugs],
             scores=[float(scores_by_id[row["gsm"]][p]) for p in pathways])
        for row in sorted(predictions, key=lambda r: r["gsm"])
    ]
    associations = {drug: {} for drug in drugs}
    for row in tests:
        target = associations[row["drug_name"]]
        pathway = row["hallmark"]
        if pathway in target or int(row["n_tumors"]) != len(ids) or int(row["n_studies"]) != len(studies):
            raise ValueError("Duplicate association or inconsistent cohort size")
        target[pathway] = dict(rho=float(row["mean_within_gse_spearman_rho"]), q=float(row["bh_fdr"]),
                               byStudy=[float(row["rho_" + study]) for study in studies])
    if any(set(rows) != set(pathways) for rows in associations.values()):
        raise ValueError("Incomplete drug and Hallmark grid")
    payload = dict(studies=studies, drugs=drugs, pathways=pathways, samples=samples, associations=associations)
    encoded = json.dumps(payload, separators=(",", ":"), allow_nan=False)
    (APP / "src/assets/tumor-results.json").write_text(encoded, encoding="utf-8")


if __name__ == "__main__":
    export()
