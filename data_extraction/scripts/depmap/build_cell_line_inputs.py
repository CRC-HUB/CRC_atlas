"""Rebuild the four curated CSVs for the original 61-model colorectal cohort.

The inputs are the local DepMap archive's Broad and Sanger model lists, Sanger/Broad
RNA extracts, GDSC2 responses, CCLE responses and crosswalk, the PRISM secondary
extract, and CTRPv2 fits. HCC-56 uses the Broad 24Q4 TPM matrix and a saved count
profile for PR-4Gx3lv. The script runs offline and requires only Python's standard
library. It writes metadata, merged IC50, log2(TPM + 1), and RSEM expected counts
to input_data/cell_line_inputs by default. Use --output-dir for a separate run.

Functions:
    read_table loads a CSV's header and records.
    build_responses selects the original screen per model and merges IC50 records.
    harmonize_drug_names applies the original reviewed aliases.
    add_ctrpv2_responses adds the three models selected from CTRPv2.
    build_metadata joins the response cohort to Broad and Sanger annotations.
    read_hcc56_tpm reads unique gene symbols from the separate Broad TPM profile.
    read_hcc56_counts loads the saved Broad expected counts by gene ID.
    write_expression projects one RNA matrix onto the curated models.
    write_table and build_inputs stage, validate, and publish the four outputs.
    main reads the command-line paths and runs the build.
"""

import argparse
import csv
import filecmp
import gzip
import math
import os
import re
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
METADATA_FILE = "crc_61_model_metadata.csv"
RESPONSE_FILE = "crc_merged_drug_response_61_models_ic50_filtered.csv"
TPM_FILE = "crc_log2tpm_61_drug_screen_models.csv"
COUNTS_FILE = "crc_rsem_expected_counts_61_drug_screen_models.csv"
GENE_COLUMNS = ["gene_symbol", "ensembl_gene_id", "gene_id"]
HCC56 = "SIDM00597"
REVIEWED_MODEL_IDS = {HCC56: "ACH-000467", "SIDM00842": "ACH-002219"}
# Sanger IDs in the order the three CTRPv2 models were appended in the RNA tables.
CTRP_MODELS = {"SIDM00192": 220, "SIDM00497": 208, "SIDM00787": 231}
RESPONSE_FIELDS = [
    "sanger_model_id", "model_name", "depmap_model_id", "response_source",
    "drug_id", "drug_name", "target_annotation", "gdsc2_ln_ic50", "gdsc2_auc",
    "ccle_ic50_um", "ccle_actarea", "ccle_amax", "prism_ic50", "prism_auc",
]
RESPONSE_COLUMNS = {
    "GDSC2": {
        "SANGER_MODEL_ID": "sanger_model_id", "DATASET": "response_source",
        "DRUG_ID": "drug_id", "DRUG_NAME": "drug_name", "PUTATIVE_TARGET": "target_annotation",
    },
    "CCLE": {"Compound": "drug_name", "Target": "target_annotation"},
    "PRISM": {
        "sanger_model_id": "sanger_model_id", "depmap_id": "depmap_model_id",
        "broad_id": "drug_id", "name": "drug_name", "target": "target_annotation",
    },
}
IC50_FIELDS = {"GDSC2": "gdsc2_ln_ic50", "CCLE": "ccle_ic50_um", "PRISM": "prism_ic50"}
EXPECTED_RESPONSES = {"GDSC2": 12997, "CCLE": 140, "PRISM": 3125, "CTRPv2": 659}

# Preserve the reviewed decisions from the original export for these fixed releases.
GDSC_SYNONYMS = {
    "17-aag": "Tanespimycin", "azd6244": "Selumetinib", "azd8931": "Sapitinib",
    "bvd-523": "Ulixertinib", "epz-5676": "EPZ5676", "gdc-0068": "Ipatasertib",
    "gdc-0941": "Pictilisib", "gsk2110183": "Afuresertib", "nvp-bez235": "Dactolisib",
    "pd-0325901": "PD0325901", "pd-0332991": "Palbociclib", "pf2341066": "Crizotinib",
    "plx4720": "PLX-4720", "sb-590885": "SB590885", "sirolimus": "Rapamycin",
    "tw-37": "TW 37", "ve-821": "VE821", "ym-155": "Sepantronium bromide",
    "zm-447439": "ZM447439",
}
GDSC_SPELLINGS = {
    "abt-737": "ABT737", "lcl-161": "LCL161", "sb-505124": "SB505124",
    "mycophenolic-acid": "Mycophenolic acid",
}
UNRESOLVED_DRUG_NAMES = {
    "azd1480": "conflicting_reference_alias",
    "obatoclax": "chemical_form_unconfirmed",
    "nutlin-3": "chemical_form_unconfirmed",
}
ORIGIN_REVIEW = {
    "ACH-000467": ("Flagged identity", "Ascites",
                   "Cellosaurus identifies this as an HSC-57 gastric cancer derivative.",
                   "https://www.cellosaurus.org/CVCL_2917"),
    "ACH-002219": ("Primary-derived", "Sigmoid colon",
                   "COLO-320-HSR is a derivative with an in situ sigmoid colon origin.",
                   "https://www.cellosaurus.org/CVCL_0220"),
    "ACH-000963": ("Metastatic", "Lymph node",
                   "Cellosaurus supports the Broad origin label. Sanger tissue_status is Tumour.",
                   "https://www.cellosaurus.org/CVCL_2873"),
    "ACH-002345": ("Metastatic", "Inguinal lymph node",
                   "Derivation report identifies an inguinal lymph node metastasis from rectal cancer. "
                   "Sanger tissue_status is Tumour.", "https://doi.org/10.11477/mf.2425900388"),
    "ACH-000403": ("Metastatic", "Lymph node",
                   "Cellosaurus identifies a lymph node metastasis. Sanger specifies common duct node.",
                   "https://www.cellosaurus.org/CVCL_1587"),
    "ACH-000842": ("Primary", "Colon",
                   "ATCC identifies a primary colon tumour. Broad and Sanger collection-site fields give lymph node.",
                   "https://www.atcc.org/products/ccl-228"),
    "ACH-000651": ("Metastatic", "Lymph node",
                   "Same patient as SW480. Cellosaurus and Broad support lymph node origin.",
                   "https://www.cellosaurus.org/CVCL_0547"),
    "ACH-000286": ("Primary", "Rectum", "Cellosaurus corroborates the origin and site.",
                   "https://www.cellosaurus.org/CVCL_5002"),
    "ACH-000683": ("Metastatic", "Abdominal wall", "Cellosaurus corroborates the origin and site.",
                   "https://www.cellosaurus.org/CVCL_5071"),
    "ACH-001061": ("Primary", "Colon", "ATCC reports a colon specimen and the same donor as HCT-15.",
                   "https://www.atcc.org/products/ccl-221"),
}


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        fields, rows = reader.fieldnames, list(reader)
    if not fields or len(fields) != len(set(fields)) or any(None in row or None in row.values() for row in rows):
        raise ValueError(f"Unexpected CSV layout in {path}")
    return fields, rows


def build_responses(depmap, broad, sanger):
    sanger_dir = depmap / "sanger_crc_rnaseq"
    ccle_dir = depmap / "ccle_pharmacological"
    gdsc2_path = sanger_dir / "results/all_crc/gdsc2_drug_response.csv"
    ccle_path = ccle_dir / "CCLE_NP24.2009_Drug_data_2015.02.24.csv"
    prism_path = sanger_dir / "prism_comparison/archive/prism_colorectal_drug_response_27_models.csv"
    ccle_crosswalk = {
        row["ccle_cell_line_name"]: row
        for row in read_table(ccle_dir / "ccle_colorectal_model_coverage.csv")[1]
    }
    model_ids = {sid: row["BROAD_ID"] for sid, row in sanger.items() if row["BROAD_ID"]}
    for sid, mid in REVIEWED_MODEL_IDS.items():
        if model_ids.get(sid, mid) != mid:
            raise ValueError(f"Conflicting reviewed model ID for {sid}")
        model_ids[sid] = mid

    fields = RESPONSE_FIELDS.copy()
    responses = []
    assigned = set()
    for screen, path in (("GDSC2", gdsc2_path), ("CCLE", ccle_path), ("PRISM", prism_path)):
        raw_fields, source_rows = read_table(path)
        aliases = RESPONSE_COLUMNS[screen]
        prefix = screen.lower() + "_"
        columns = {
            key: aliases.get(key, prefix + re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"))
            for key in raw_fields
        }
        if len(set(columns.values())) != len(columns):
            raise ValueError(f"Duplicate merged column names for {screen}")
        fields.extend(name for name in columns.values() if name not in fields)
        included = set()
        for row in source_rows:
            if screen == "CCLE":
                mapping = ccle_crosswalk.get(row["CCLE Cell Line Name"])
                if not mapping:
                    continue
                sid = mapping["sanger_model_id"]
            else:
                sid = row["SANGER_MODEL_ID" if screen == "GDSC2" else "sanger_model_id"]
            if sid in assigned:
                continue
            mid = model_ids[sid]
            name = broad[mid]["CellLineName"] if sid == HCC56 else sanger[sid]["model_name"]
            merged = {"sanger_model_id": sid, "model_name": name, "depmap_model_id": mid, "response_source": screen}
            for key, column in columns.items():
                if column in merged and merged[column] != row[key]:
                    raise ValueError(f"{screen} {sid} disagrees with the model crosswalk in {key}")
                merged[column] = row[key]
            if screen == "CCLE" and mid != mapping["depmap_model_id"]:
                raise ValueError(f"CCLE and Sanger disagree on the Broad model ID for {sid}")
            ic50 = merged[IC50_FIELDS[screen]]
            if ic50.strip().casefold() in {"", "na", "nan"}:
                continue
            if not math.isfinite(float(ic50)):
                raise ValueError(f"Non-finite {screen} IC50 for {sid}: {ic50}")
            responses.append(merged)
            included.add(sid)
        expected_models = {"GDSC2": 48, "CCLE": 6, "PRISM": 4}[screen]
        if len(included) != expected_models:
            raise ValueError(f"Expected {expected_models} assigned {screen} models, found {len(included)}")
        assigned.update(included)

    harmonize_drug_names(responses)
    fields.extend(("drug_name_original", "drug_name_mapping", "ctrpv2_ln_ic50", "ctrpv2_auc", "ctrpv2_pubchem_id"))
    if assigned.intersection(CTRP_MODELS):
        raise ValueError("A CTRPv2 addition is already in the original 58-model cohort")
    cache = depmap / "broad_depmap_24Q4/.source_cache"
    add_ctrpv2_responses(cache / "CTRPv2_CurveCurator_Zenodo23916090.csv", responses, broad, model_ids)
    if Counter(row["response_source"] for row in responses) != EXPECTED_RESPONSES:
        raise ValueError("Merged response counts differ from the original cohort")
    return fields, responses


def harmonize_drug_names(responses):
    canonical = {" ".join(row["drug_name"].split()).casefold(): row["drug_name"]
                 for row in responses if row["response_source"] == "GDSC2"}
    for row in responses:
        original = row["drug_name"]
        key = " ".join(original.split()).casefold()
        if row["response_source"] == "GDSC2":
            name, method = original, "original_gdsc2_name"
        elif key in canonical:
            name, method = canonical[key], "matches_gdsc2_name"
        elif key in UNRESOLVED_DRUG_NAMES:
            name, method = original, UNRESOLVED_DRUG_NAMES[key]
        elif key in GDSC_SYNONYMS:
            name, method = GDSC_SYNONYMS[key], "documented_gdsc2_synonym"
        elif key in GDSC_SPELLINGS:
            name, method = GDSC_SPELLINGS[key], "gdsc2_spelling_variant"
        else:
            name, method = original, "no_confirmed_gdsc2_name"
        row.update(drug_name=name, drug_name_original=original, drug_name_mapping=method)


def add_ctrpv2_responses(path, responses, broad, model_ids):
    crosswalk = {broad[model_ids[sid]]["RRID"]: sid for sid in CTRP_MODELS}
    if len(crosswalk) != len(CTRP_MODELS) or "" in crosswalk:
        raise ValueError("The CTRPv2 Cellosaurus crosswalk is incomplete")
    aliases = defaultdict(set)
    for row in responses:
        key = row["drug_name_original"].strip().casefold()
        mapping = row["drug_name_mapping"]
        if mapping == "original_gdsc2_name":
            mapping = "matches_gdsc2_name"
        if mapping in {"matches_gdsc2_name", "documented_gdsc2_synonym", "gdsc2_spelling_variant"}:
            aliases[key].add((row["drug_name"], mapping))

    counts = Counter()
    compounds = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            sid = crosswalk.get(row["cellosaurus_id"])
            ic50 = row["LN_IC50_curvecurator"]
            if sid is None or ic50 in {"", "NA"}:
                continue
            auc = row["AUC_curvecurator"]
            if (not math.isfinite(float(auc)) or
                    not math.isclose(float(ic50), math.log(float(row["IC50_curvecurator"]) * 1e6), abs_tol=1e-10)):
                raise ValueError(f"Unexpected CTRPv2 response scales for {sid}")
            raw_name = row["drug_name"]
            key = raw_name.strip().casefold()
            candidates = aliases[key] if key not in UNRESOLVED_DRUG_NAMES else set()
            names = {name for name, _ in candidates}
            name, method = raw_name, "no_confirmed_gdsc2_name"
            if len(names) == 1:
                name, = names
                method = min(mapping for _, mapping in candidates)
            compound = row["master_cpd_id"]
            if not compound or (sid, compound) in compounds:
                raise ValueError(f"Unexpected CTRPv2 compound ID for {sid}: {compound}")
            compounds.add((sid, compound))
            mid = model_ids[sid]
            counts[sid] += 1
            responses.append({
                "sanger_model_id": sid, "model_name": broad[mid]["CellLineName"], "depmap_model_id": mid,
                "response_source": "CTRPv2", "drug_id": compound, "drug_name": name,
                "drug_name_original": raw_name, "drug_name_mapping": method, "ctrpv2_ln_ic50": ic50,
                "ctrpv2_auc": auc, "ctrpv2_pubchem_id": row["pubchem_id"],
            })
    if counts != CTRP_MODELS:
        raise ValueError(f"Unexpected CTRPv2 coverage by model: {dict(counts)}")


def build_metadata(responses, broad, sanger):
    ids_by_model = defaultdict(set)
    sources = defaultdict(set)
    for row in responses:
        mid = row["depmap_model_id"]
        ids_by_model[mid].add(row["sanger_model_id"])
        sources[mid].add(row["response_source"])
    if len(ids_by_model) != 61 or any(len(ids) != 1 for ids in ids_by_model.values()):
        raise ValueError("Expected one Sanger ID per Broad model for all 61 models")
    metadata = []
    for mid, ids in ids_by_model.items():
        sid, = ids
        broad_model = broad[mid]
        sanger_model = {} if sid == HCC56 else sanger[sid]
        if (sanger_model.get("BROAD_ID") not in {None, "", mid} or
                (broad_model["RRID"] and sanger_model.get("RRID") not in {None, "", broad_model["RRID"]})):
            raise ValueError(f"Broad and Sanger annotations disagree for {mid} and {sid}")
        origin, site, note, reference = ORIGIN_REVIEW.get(mid, (broad_model["PrimaryOrMetastasis"] or "Unknown", "", "", ""))
        metadata.append({
            "depmap_model_id": mid,
            "sanger_model_id": sid,
            "model_name": broad_model["CellLineName"],
            "model_type": broad_model["ModelType"],
            "origin_category": origin,
            "reviewed_collection_site": site,
            "origin_review_note": note,
            "origin_review_source": reference,
            "broad_primary_or_metastasis": broad_model["PrimaryOrMetastasis"],
            "broad_sample_collection_site": broad_model["SampleCollectionSite"],
            "sanger_tissue_status": sanger_model.get("tissue_status", ""),
            "sanger_sample_site": sanger_model.get("sample_site", ""),
            "broad_oncotree_primary_disease": broad_model["OncotreePrimaryDisease"],
            "broad_oncotree_subtype": broad_model["OncotreeSubtype"],
            "broad_oncotree_code": broad_model["OncotreeCode"],
            "sanger_cancer_type_detail": sanger_model.get("cancer_type_detail", ""),
            "sanger_msi_status": sanger_model.get("msi_status", ""),
            "sanger_ploidy_wes": sanger_model.get("ploidy_wes", ""),
            "sanger_mutational_burden": sanger_model.get("mutational_burden", ""),
            "broad_patient_id": broad_model["PatientID"],
            "sanger_patient_id": sanger_model.get("patient_id", ""),
            "sanger_sample_id": sanger_model.get("sample_id", ""),
            "cellosaurus_id": broad_model["RRID"],
            "broad_age_at_sampling": broad_model["Age"],
            "broad_sex": broad_model["Sex"],
            "broad_reported_race": broad_model["PatientRace"],
            "sanger_age_at_sampling": sanger_model.get("age_at_sampling", ""),
            "sanger_sample_treatment": sanger_model.get("sample_treatment", ""),
            "broad_growth_pattern": broad_model["GrowthPattern"],
            "sanger_growth_properties": sanger_model.get("growth_properties", ""),
            "sanger_model_relations_comment": sanger_model.get("model_relations_comment", ""),
            "drug_response_sources": "|".join(sorted(sources[mid])),
        })
    if len({row["sanger_model_id"] for row in metadata}) != len(metadata):
        raise ValueError("A Sanger model matched more than one Broad model")
    return sorted(metadata, key=lambda row: (row["origin_category"], row["model_name"].casefold()))


def read_hcc56_tpm(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        symbols = [label.rsplit(" (", 1)[0] for label in next(rows)[1:]]
        matches = [row[1:] for row in rows if row[0] == REVIEWED_MODEL_IDS[HCC56]]
    if len(matches) != 1:
        raise ValueError("The Broad TPM file must contain one HCC-56 profile")
    frequencies = Counter(symbols)
    return {symbol: value for symbol, value in zip(symbols, matches[0], strict=True) if frequencies[symbol] == 1}


def read_hcc56_counts(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source)
        counts = {row["gene_id"]: row["expected_count"] for row in reader}
    if len(counts) != 36687 or any(not math.isfinite(float(value)) for value in counts.values()):
        raise ValueError("The archived Broad HCC-56 counts are incomplete")
    return counts


def write_expression(source, output, ids, hcc56, *, counts):
    with gzip.open(source, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        header = [next(reader) for _ in range(4)]
        if ([row[0] for row in header[:3]] != ["model_id", "model_name", "data_source"]
                or header[3][:3] != GENE_COLUMNS or len(set(header[0][3:])) != len(header[0][3:])):
            raise ValueError(f"Unexpected RNA matrix layout in {source}")
        positions = {sid: i for i, sid in enumerate(header[0][3:], start=3)}
        if set(ids).difference(positions) != {HCC56}:
            raise ValueError(f"Unexpected missing model columns in {source}")
        indices = [positions.get(sid) for sid in ids]
        source_label = "Broad 24Q4 (PR-4Gx3lv)" if counts else "Broad 24Q4 protein-coding model-level"
        fallback_labels = [HCC56, "HCC-56", source_label, ""]
        if not counts:
            frequencies = Counter(row[0] for row in reader)
            stream.seek(0)
            reader = csv.reader(stream)
            for _ in range(4):
                next(reader)
            hcc56 = {symbol: value for symbol, value in hcc56.items() if frequencies[symbol] == 1}
        genes = []
        used_profile_keys = set()
        with output.open("w", encoding="utf-8-sig", newline="") as target:
            writer = csv.writer(target)
            for row, fallback in zip(header, fallback_labels, strict=True):
                writer.writerow(row[:3] + [row[i] if i is not None else fallback for i in indices])
            for row in reader:
                if len(row) != len(header[0]):
                    raise ValueError(f"Unexpected RNA row width at line {reader.line_num} in {source}")
                keys = tuple(row[:3])
                profile_key = row[2] if counts else row[0]
                if profile_key in hcc56:
                    used_profile_keys.add(profile_key)
                writer.writerow(row[:3] + [row[i] if i is not None else hcc56.get(profile_key, "NA") for i in indices])
                genes.append(keys)
    if len(genes) != 41145 or len({gene[2] for gene in genes}) != len(genes):
        raise ValueError(f"Unexpected number of unique genes in {source}")
    if counts and used_profile_keys != hcc56.keys():
        raise ValueError("Some saved HCC-56 count IDs are absent from the merged RNA matrix")
    return genes


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def build_inputs(depmap, output):
    broad_dir = depmap / "broad_depmap_24Q4"
    sanger_dir = depmap / "sanger_crc_rnaseq"
    extracts = sanger_dir / "results/all_crc"
    broad = {row["ModelID"]: row for row in read_table(broad_dir / "Model.csv")[1]}
    sanger = {row["model_id"]: row for row in read_table(sanger_dir / "model_list_20261013.csv")[1]}
    fields, responses = build_responses(depmap, broad, sanger)
    metadata = build_metadata(responses, broad, sanger)
    ids = {row["sanger_model_id"] for row in metadata}
    matrix_order = sorted(ids - CTRP_MODELS.keys() - {HCC56}) + [HCC56, *CTRP_MODELS]
    if len(matrix_order) != len(ids) or set(matrix_order) != ids:
        raise ValueError("The expression columns and response models differ")
    tpm_profile = read_hcc56_tpm(broad_dir / "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    count_profile = read_hcc56_counts(broad_dir / "hcc56_broad_24q4_expected_counts.csv.gz")

    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".csv-", dir=output) as staging:
        draft = Path(staging)
        write_table(draft / METADATA_FILE, list(metadata[0]), metadata)
        write_table(draft / RESPONSE_FILE, fields, responses)
        tpm_genes = write_expression(extracts / "crc_rsem_tpm.csv.gz", draft / TPM_FILE, matrix_order,
                                     tpm_profile, counts=False)
        count_genes = write_expression(extracts / "crc_rsem_expected_count.csv.gz", draft / COUNTS_FILE, matrix_order,
                                       count_profile, counts=True)
        if tpm_genes != count_genes:
            raise ValueError("The TPM and expected-count gene annotations differ")
        filenames = (METADATA_FILE, RESPONSE_FILE, TPM_FILE, COUNTS_FILE)
        existing = {name for name in filenames if (output / name).exists()}
        different = [name for name in filenames if name in existing
                     and not filecmp.cmp(draft / name, output / name, shallow=False)]
        if different:
            raise FileExistsError(f"Existing CSVs differ: {', '.join(different)}. Use --output-dir to keep both versions.")
        for name in filenames:
            if name not in existing:
                # Publish a complete file without replacing a file created by another run.
                target = output / name
                staged = draft / name
                try:
                    if os.name == "nt":
                        staged.rename(target)
                    else:
                        target.hardlink_to(staged)
                except FileExistsError:
                    if not filecmp.cmp(staged, target, shallow=False):
                        raise
            print(output / name)
    print(f"{len(metadata)} models, {len(tpm_genes):,} genes in each matrix, {len(responses):,} IC50 records.")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n", 1)[0])
    parser.add_argument("--source-dir", type=Path, default=ROOT / "local_rebuild_inputs/DepMap",
                        help="Path to the archived DepMap sources.")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "input_data/cell_line_inputs",
                        help="Folder for the four curated CSVs. Existing differing files are kept.")
    args = parser.parse_args()
    build_inputs(args.source_dir, args.output_dir)


if __name__ == "__main__":
    main()
