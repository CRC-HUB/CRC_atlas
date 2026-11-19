"""Extract colorectal cell-line expression and fitted GDSC2 drug response."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from zipfile import ZipFile

from openpyxl import load_workbook

from remote_zip import Remote

HERE = Path(__file__).resolve().parent
MODEL_LIST = HERE / "model_list_20261013.csv"
RNA_ARCHIVE = "rnaseq_merged_20260323.zip"
RNA_URL = f"https://cog.sanger.ac.uk/cmp/download/{RNA_ARCHIVE}"
RNA_ARCHIVE_BYTES = 1_291_769_946
GDSC_FILE = "GDSC2_fitted_dose_response_27Oct23.xlsx"
GDSC_URL = f"https://cmp.cog.sanger.ac.uk/download/{GDSC_FILE}"
GDSC_BYTES = 22_112_537
METRICS = ("tpm", "expected_count")


def select_models(cell_lines, parser):
    with MODEL_LIST.open(encoding="utf-8-sig", newline="") as source:
        models = [
            row for row in csv.DictReader(source)
            if row["cancer_type"] == "Colorectal Carcinoma"
            and row["model_type"] == "Cell Line"
        ]
    by_id = {row["model_id"]: row for row in models}
    if len(by_id) != len(models) or not by_id:
        raise ValueError("The colorectal model list is empty or contains duplicate model IDs")
    if not cell_lines:
        return by_id

    selected = {}
    for query in cell_lines:
        key = query.strip().casefold()
        matches = [
            row for row in models
            if key in {row["model_id"].casefold(), row["model_name"].casefold()}
        ]
        if len(matches) != 1:
            parser.error(f"{query!r} did not match a single colorectal cell line. Use a Sanger model ID.")
        row = matches[0]
        selected[row["model_id"]] = row
    return selected


def get_gdsc_workbook(cache):
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / GDSC_FILE
    if path.is_file() and path.stat().st_size == GDSC_BYTES:
        return path

    print("Downloading Sanger's fitted GDSC2 workbook", flush=True)
    with TemporaryDirectory(dir=cache) as temporary:
        partial = Path(temporary) / GDSC_FILE
        with urlopen(GDSC_URL, timeout=60) as response, partial.open("wb") as output:
            copyfileobj(response, output, length=1024 * 1024)
        if partial.stat().st_size != GDSC_BYTES:
            raise ValueError(f"Unexpected size for {GDSC_FILE}: {partial.stat().st_size} bytes")
        partial.replace(path)
    return path


def extract_drug_responses(workbook_path, models, destination):
    workbook = load_workbook(workbook_path, read_only=True, data_only=True)
    counts = Counter()
    try:
        rows = workbook.worksheets[0].values
        columns = next(rows)
        required = {"DATASET", "SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "LN_IC50", "AUC"}
        if not required.issubset(columns):
            raise ValueError(f"Missing GDSC2 columns: {sorted(required - set(columns))}")
        model_index = columns.index("SANGER_MODEL_ID")
        dataset_index = columns.index("DATASET")
        with destination.open("w", encoding="utf-8", newline="") as output:
            writer = csv.writer(output)
            writer.writerow(columns)
            for row in rows:
                model_id = row[model_index]
                if model_id in models and row[dataset_index] == "GDSC2":
                    writer.writerow(row)
                    counts[model_id] += 1
    finally:
        workbook.close()
    return counts


def extract_expression(archive, metric, models, destination):
    member = f"rnaseq_merged_rsem_{metric}_20260323.csv"
    print(f"Reading {member}", flush=True)
    with archive.open(member) as compressed, io.TextIOWrapper(
        compressed, encoding="utf-8-sig", newline=""
    ) as source, gzip.open(destination, "wt", encoding="utf-8", newline="") as output:
        rows = csv.reader(source)
        header = next(rows)
        if header[0] != "model_id":
            raise ValueError(f"Unexpected model ID row in {member}")
        selected = [(index, value) for index, value in enumerate(header[3:], 3) if value in models]
        model_ids = [value for _, value in selected]
        if len(set(model_ids)) != len(model_ids):
            raise ValueError(f"Duplicate model IDs in {member}")
        columns = [0, 1, 2] + [index for index, _ in selected]
        writer = csv.writer(output)
        writer.writerow([header[index] for index in columns])
        for row_number, row in enumerate(rows, 2):
            if len(row) != len(header):
                raise ValueError(f"Unexpected column count in {member} at row {row_number}")
            writer.writerow([row[index] for index in columns])
            if row_number % 10_000 == 0:
                print(f"{metric}: {row_number:,} rows read", flush=True)
    return model_ids


def write_coverage(path, models, tpm_ids, count_ids, drug_counts):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow([
            "sanger_model_id", "cell_line_name", "broad_model_id", "msi_status",
            "has_log2_tpm_plus_1", "has_expected_counts", "gdsc2_response_rows",
            "has_both_expression_matrices_and_gdsc2",
        ])
        for model_id, model in models.items():
            has_tpm = model_id in tpm_ids
            has_counts = model_id in count_ids
            responses = drug_counts[model_id]
            writer.writerow([
                model_id, model["model_name"], model["BROAD_ID"], model["msi_status"],
                has_tpm, has_counts, responses, has_tpm and has_counts and responses > 0,
            ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cell-line", action="append", metavar="NAME_OR_SIDM",
        help="Select a colorectal cell line by name or Sanger ID. Repeat to select more than one.",
    )
    parser.add_argument("--output", type=Path, help="Directory for the filtered results.")
    args = parser.parse_args()

    models = select_models(args.cell_line, parser)
    cohort = "all_crc"
    if args.cell_line:
        cohort = next(iter(models)) if len(models) == 1 else "selected_crc"
    output = args.output or HERE / "results" / cohort
    output.mkdir(parents=True, exist_ok=True)
    cache = HERE / ".source_cache"
    print(f"Selected {len(models)} colorectal cell lines", flush=True)

    with TemporaryDirectory(dir=output) as temporary:
        staging = Path(temporary)
        drug_path = staging / "gdsc2_drug_response.csv"
        drug_counts = extract_drug_responses(get_gdsc_workbook(cache), models, drug_path)
        print(f"GDSC2: {drug_counts.total():,} rows across {len(drug_counts)} cell lines", flush=True)

        expression_ids = {}
        with Remote(
            RNA_URL, RNA_ARCHIVE_BYTES,
            cache_dir=cache / RNA_ARCHIVE, block_size=4 * 1024 * 1024,
        ) as remote:
            with ZipFile(remote) as archive:
                for metric in METRICS:
                    matrix = staging / f"crc_rsem_{metric}.csv.gz"
                    expression_ids[metric] = extract_expression(archive, metric, models, matrix)
                    (staging / f"{metric}_model_ids.json").write_text(
                        json.dumps(expression_ids[metric], indent=2) + "\n", encoding="utf-8"
                    )

        tpm_ids, count_ids = (set(expression_ids[metric]) for metric in METRICS)
        write_coverage(staging / "cell_line_coverage.csv", models, tpm_ids, count_ids, drug_counts)
        for path in staging.iterdir():
            path.replace(output / path.name)

    paired = tpm_ids & count_ids & drug_counts.keys()
    print(f"RNA expression: {len(tpm_ids)} TPM and {len(count_ids)} expected-count profiles", flush=True)
    print(f"Both expression matrices and GDSC2: {len(paired)} cell lines", flush=True)
    print(f"Results: {output.resolve()}", flush=True)


if __name__ == "__main__":
    main()
