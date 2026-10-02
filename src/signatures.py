"""Build SBS96 and ID83 matrices from passing MAFs in a completed QC run.

This module does not install references, fit signatures, or assign process labels.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import gzip
import hashlib
import json
import re
import shutil
from collections import Counter
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path
from typing import Callable

import yaml


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "config" / "signature_config.yaml"
REQUIRED_MAF = {"NCBI_Build", "Chromosome", "Start_Position", "End_Position",
                "Reference_Allele", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Variant_Type"}
# The SigProfiler MAF converter reads these positions, not just the column names.
SIGPROFILER_MAF_POSITIONS = {4: "Chromosome", 5: "Start_Position", 6: "End_Position",
                             10: "Reference_Allele", 12: "Tumor_Seq_Allele2",
                             15: "Tumor_Sample_Barcode"}
SIX_CLASSES = {"C>A", "C>G", "C>T", "T>A", "T>C", "T>G"}


def load_config(path: Path = DEFAULT_CONFIG) -> dict:
    with Path(path).open(encoding="utf-8") as handle:
        document = yaml.safe_load(handle)
    section = document.get("matrix_generation") if isinstance(document, dict) else None
    if not isinstance(section, dict) or section.get("reference_genome") != "GRCh38":
        raise ValueError("matrix_generation must specify reference_genome: GRCh38")
    result = dict(section)
    for key in ("qc_run", "output_root"):
        value = result.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"matrix_generation.{key} must be a non-empty path")
        given = Path(value)
        result[key] = (given if given.is_absolute() else ROOT / given).resolve()
    if result["qc_run"] == result["output_root"]:
        raise ValueError("QC and matrix output paths must differ")
    return result


def read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict], columns: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def select_files(config: dict) -> tuple[dict, list[dict], list[dict]]:
    """Cross-check the full QC manifest and choose only verified passes."""
    qc_run = config["qc_run"]
    with (qc_run / "run_manifest.json").open(encoding="utf-8") as handle:
        manifest = json.load(handle)
    if manifest.get("mode") != "full_cohort" or Path(manifest.get("results_run", "")).resolve() != qc_run:
        raise ValueError("Expected the specified full-cohort QC run")
    raw_run = Path(manifest.get("raw_run", "")).resolve()
    if not raw_run.is_dir():
        raise ValueError(f"Raw MAF directory does not exist: {raw_run}")
    files = manifest.get("files")
    summaries = read_csv(qc_run / "file_qc.csv")
    if not isinstance(files, list) or len(files) != 552 or len(summaries) != 552:
        raise ValueError("Expected 552 rows in both QC manifest and file_qc.csv")
    summaries_by_id = {row["file_id"]: row for row in summaries}
    if len(summaries_by_id) != 552:
        raise ValueError("Duplicate file ID in QC table")
    included, excluded = [], []
    patients, ids = set(), set()
    for file in files:
        file_id, patient = file["file_id"], file["case_submitter_id"]
        if file_id in ids or patient in patients:
            raise ValueError("Duplicate patient or file in QC manifest")
        ids.add(file_id)
        patients.add(patient)
        name = file["file_name"]
        if not re.fullmatch(r"[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}", file_id):
            raise ValueError(f"Invalid file UUID: {file_id}")
        if Path(name).name != name or "\\" in name or not name.endswith(".maf.gz"):
            raise ValueError(f"Unsafe MAF filename: {name}")
        qc = summaries_by_id.get(file_id)
        if qc is None or any((qc["case_submitter_id"] != patient,
                              qc["project_id"] != file["project_id"],
                              qc["file_name"] != name,
                              qc["expected_bytes"] != str(file["file_size"]),
                              qc["actual_bytes"] != str(file["file_size"]),
                              qc["expected_md5"].lower() != file["md5sum"].lower(),
                              qc["actual_md5"].lower() != file["md5sum"].lower())):
            raise ValueError(f"{file_id}: QC table disagrees with manifest")
        if qc["download_status"] != "verified" or qc["qc_status"] not in {"pass", "warning", "fail"}:
            raise ValueError(f"{file_id}: QC not completed with verified download")
        item = {**file, "qc_status": qc["qc_status"],
                "variant_rows": int(qc["variant_rows"]),
                "variant_type_counts": json.loads(qc["variant_type_counts"]),
                "observed_tumour_barcodes": json.loads(qc["observed_tumour_barcodes"]),
                "raw_path": raw_run / file_id / name}
        (included if qc["qc_status"] == "pass" else excluded).append(item)
    if Counter(row["project_id"] for row in included) != {"TCGA-COAD": 403, "TCGA-READ": 147}:
        raise ValueError("Expected 550 passing MAFs: 403 COAD and 147 READ")
    if {row["case_submitter_id"] for row in excluded} != {"TCGA-AG-A025", "TCGA-EF-5831"}:
        raise ValueError("Unexpected excluded patients")
    issue_ids = {row["file_id"] for row in read_csv(qc_run / "issues.csv")}
    if any(row["file_id"] in issue_ids for row in included):
        raise ValueError("A passing file has QC issues; inspect the saved QC run")
    return manifest, included, excluded


def dependency_status() -> dict:
    """Check installed components; never download them."""
    try:
        version = metadata.version("SigProfilerMatrixGenerator")
    except metadata.PackageNotFoundError:
        return {"package_installed": False, "version": None, "grch38_installed": False}
    try:
        from SigProfilerMatrixGenerator.scripts import reference_genome_manager
        installed = reference_genome_manager.ReferenceGenomeManager().is_genome_installed("GRCh38")
    except (ImportError, OSError, AttributeError) as exc:
        return {"package_installed": True, "version": version, "grch38_installed": False,
                "reference_check_error": str(exc)}
    return {"package_installed": True, "version": version, "grch38_installed": bool(installed)}


def verify_inputs(included: list[dict]) -> None:
    """Recheck downloaded bytes and tumour identities before creating a run."""
    barcodes = set()
    for file in included:
        path = file["raw_path"]
        if not path.is_file() or path.stat().st_size != file["file_size"]:
            raise ValueError(f"{file['file_id']}: missing or changed MAF")
        digest = hashlib.md5()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        if digest.hexdigest() != file["md5sum"].lower():
            raise ValueError(f"{file['file_id']}: MD5 mismatch")
        observed = file["observed_tumour_barcodes"]
        if len(observed) != 1 or not observed[0].startswith(file["case_submitter_id"] + "-"):
            raise ValueError(f"{file['file_id']}: expected one patient-matching tumour barcode")
        if observed[0] in barcodes:
            raise ValueError(f"{file['file_id']}: tumour barcode used twice")
        barcodes.add(observed[0])


def six_class(ref: str, alt: str) -> str:
    """Orient a valid SNP to its pyrimidine base-change class."""
    if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        raise ValueError(f"Invalid SNP alleles: {ref}>{alt}")
    if ref in "AG":
        ref, alt = ref.translate(str.maketrans("ACGT", "TGCA")), alt.translate(str.maketrans("ACGT", "TGCA"))
    result = f"{ref}>{alt}"
    if result not in SIX_CLASSES:
        raise ValueError(f"Unexpected base change: {result}")
    return result


def stage_maf(file: dict, folder: Path) -> dict:
    """Decompress without altering source rows; independently recount their types."""
    target = folder / f"{file['file_id']}.maf"
    with gzip.open(file["raw_path"], "rb") as source, target.open("wb") as output:
        shutil.copyfileobj(source, output)
    counts, six = Counter(), Counter()
    with target.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader((line for line in handle if line.strip() and not line.startswith("#")), delimiter="\t")
        if not REQUIRED_MAF.issubset(reader.fieldnames or []):
            raise ValueError(f"{file['file_id']}: staged MAF lacks required columns")
        if any(len(reader.fieldnames) <= index or reader.fieldnames[index] != column
               for index, column in SIGPROFILER_MAF_POSITIONS.items()):
            raise ValueError(f"{file['file_id']}: MAF columns are not in SigProfiler's expected order")
        for row in reader:
            if row["NCBI_Build"] != "GRCh38" or row["Tumor_Sample_Barcode"] != file["observed_tumour_barcodes"][0]:
                raise ValueError(f"{file['file_id']}: staged MAF differs from QC build or tumour barcode")
            kind = row["Variant_Type"]
            counts[kind] += 1
            if kind == "SNP":
                six[six_class(row["Reference_Allele"], row["Tumor_Seq_Allele2"])] += 1
    if sum(counts.values()) != file["variant_rows"] or dict(counts) != file["variant_type_counts"]:
        raise ValueError(f"{file['file_id']}: staged MAF counts disagree with QC")
    return {"file_id": file["file_id"], "project_id": file["project_id"],
            "patient_id": file["case_submitter_id"], "tumour_barcode": file["observed_tumour_barcodes"][0],
            "source_maf": str(file["raw_path"]), "staged_maf": str(target),
            "input_rows": sum(counts.values()), "input_snp": counts["SNP"],
            "input_ins": counts["INS"], "input_del": counts["DEL"],
            "input_other": sum(v for k, v in counts.items() if k not in {"SNP", "INS", "DEL"}),
            "six_class_counts": json.dumps(six, sort_keys=True)}


def read_matrix(path: Path, expected_contexts: int) -> tuple[list[str], dict[str, dict[str, int]]]:
    """Read a SigProfiler .all file: contexts are rows, samples are columns."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        samples = header[1:]
        if not samples or len(set(samples)) != len(samples):
            raise ValueError(f"{path}: missing or duplicate sample columns")
        result = {sample: {} for sample in samples}
        contexts = []
        for row in reader:
            if len(row) != len(header) or not row[0] or row[0] in contexts:
                raise ValueError(f"{path}: malformed or duplicate context row")
            contexts.append(row[0])
            for sample, text in zip(samples, row[1:]):
                try:
                    count = int(text)
                except ValueError as exc:
                    raise ValueError(f"{path}: non-integer count") from exc
                if count < 0:
                    raise ValueError(f"{path}: negative count")
                result[sample][row[0]] = count
    if len(contexts) != expected_contexts:
        raise ValueError(f"{path}: expected {expected_contexts} contexts, found {len(contexts)}")
    return contexts, result


def find_matrix(folder: Path, project: str, kind: str) -> Path:
    matches = list(folder.rglob(f"{project}.{kind}.all"))
    if len(matches) != 1:
        raise ValueError(f"Expected one {kind} matrix under {folder}, found {len(matches)}")
    return matches[0]


def patient_matrix(contexts: list[str], matrix: dict[str, dict[str, int]],
                   staged: list[dict], output: Path, *, allow_zero_indel_samples: bool = False) -> dict[str, int]:
    barcode_to_patient = {row["tumour_barcode"]: row["patient_id"] for row in staged}
    if set(matrix) - set(barcode_to_patient):
        raise ValueError("Matrix contains an unknown tumour barcode")
    missing = set(barcode_to_patient) - set(matrix)
    if missing and not allow_zero_indel_samples:
        raise ValueError("SBS96 matrix omits staged tumour barcodes")
    if missing:
        for barcode in missing:
            matrix[barcode] = {context: 0 for context in contexts}
    patient_to_barcode = {patient: barcode for barcode, patient in barcode_to_patient.items()}
    patients = sorted(patient_to_barcode)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["MutationType", *patients])
        for context in contexts:
            writer.writerow([context, *(matrix[patient_to_barcode[patient]][context] for patient in patients)])
    return {barcode_to_patient[barcode]: sum(values.values()) for barcode, values in matrix.items()}


def exclusion_rows(excluded: list[dict], issues: list[dict]) -> list[dict]:
    codes: dict[str, set[str]] = {}
    for issue in issues:
        codes.setdefault(issue["file_id"], set()).add(issue["code"])
    return [{"project_id": file["project_id"], "patient_id": file["case_submitter_id"],
             "file_id": file["file_id"], "decision": "excluded", "qc_status": file["qc_status"],
             "issue_codes": ";".join(sorted(codes.get(file["file_id"], set())))} for file in excluded]


def run_matrices(config: dict, manifest: dict, included: list[dict], excluded: list[dict],
                 *, generator: Callable | None = None, package_version: str | None = None,
                 mode: str = "full") -> Path:
    """Build a timestamped matrix run after all read-only preflight checks."""
    verify_inputs(included)
    if generator is None:
        status = dependency_status()
        if not status["package_installed"]:
            raise RuntimeError("SigProfilerMatrixGenerator is not installed")
        if not status["grch38_installed"]:
            raise RuntimeError("SigProfilerMatrixGenerator GRCh38 reference is not installed")
        from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matgen
        generator = matgen.SigProfilerMatrixGeneratorFunc
        package_version = status["version"]
    run_id = datetime.now(timezone.utc).strftime("run_%Y%m%dT%H%M%S%fZ")
    output = config["output_root"] / run_id
    output.mkdir(parents=True, exist_ok=False)
    staged_dir, generated_dir = output / "input_mafs", output / "sigprofiler"
    staged_dir.mkdir()
    generated_dir.mkdir()
    project = "crc_phase1"
    try:
        staged = [stage_maf(file, staged_dir) for file in included]
        write_csv(output / "barcode_patient_map.csv", staged, list(staged[0]))
        included_rows = [{"project_id": file["project_id"], "patient_id": file["case_submitter_id"],
                          "file_id": file["file_id"], "decision": "included", "qc_status": "pass", "issue_codes": ""}
                         for file in included]
        decisions = included_rows + exclusion_rows(excluded, read_csv(config["qc_run"] / "issues.csv"))
        write_csv(output / "matrix_decisions.csv", decisions,
                  ["project_id", "patient_id", "file_id", "decision", "qc_status", "issue_codes"])
        with (output / "generator_stdout.log").open("w", encoding="utf-8") as stdout, \
                (output / "generator_stderr.log").open("w", encoding="utf-8") as stderr, \
                contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            generator(project, "GRCh38", str(staged_dir), exome=False, plot=False,
                      seqInfo=True, output_directory=str(generated_dir))
        sbs_contexts, sbs = read_matrix(find_matrix(generated_dir, project, "SBS96"), 96)
        id_contexts, indel = read_matrix(find_matrix(generated_dir, project, "ID83"), 83)
        sbs_counts = patient_matrix(sbs_contexts, sbs, staged, output / "SBS96.tsv")
        id_counts = patient_matrix(id_contexts, indel, staged, output / "ID83.tsv",
                                   allow_zero_indel_samples=True)
        reconciliation = []
        for row in staged:
            patient = row["patient_id"]
            snp_gap = row["input_snp"] - sbs_counts[patient]
            indel_gap = row["input_ins"] + row["input_del"] - id_counts[patient]
            if snp_gap < 0 or indel_gap < 0:
                raise ValueError(f"{patient}: matrix count exceeds MAF input count")
            reconciliation.append({"project_id": row["project_id"], "patient_id": patient,
                                   "input_snp": row["input_snp"], "sbs96_count": sbs_counts[patient],
                                   "snp_unclassified": snp_gap,
                                   "input_indel": row["input_ins"] + row["input_del"],
                                   "id83_count": id_counts[patient], "indel_unclassified": indel_gap,
                                   "input_other": row["input_other"],
                                   "status": "reconciled" if snp_gap == indel_gap == 0 else "review_unclassified"})
        write_csv(output / "count_reconciliation.csv", reconciliation, list(reconciliation[0]))
        gaps = [{"patient_id": row["patient_id"], "category": category,
                 "unclassified_count": row[column],
                 "detail": "Input calls absent from matrix; inspect SigProfiler logs and sequence-info output"}
                for row in reconciliation
                for category, column in (("SNP", "snp_unclassified"), ("INS_or_DEL", "indel_unclassified"))
                if row[column] > 0]
        write_csv(output / "matrix_issues.csv", gaps,
                  ["patient_id", "category", "unclassified_count", "detail"])
        audit = {"mode": mode,
                 "status": "needs_review" if any(r["status"] != "reconciled" for r in reconciliation)
                 else "complete", "source_qc_run": str(config["qc_run"]),
                 "source_selection_run": manifest["selection_run"], "source_raw_run": manifest["raw_run"],
                 "reference_genome": "GRCh38", "matrix_generator_version": package_version,
                 "exome_filter": False, "included_patients": len(included), "excluded_patients": len(excluded),
                 "sbs96_contexts": len(sbs_contexts), "id83_contexts": len(id_contexts),
                 "input_snp": sum(r["input_snp"] for r in reconciliation),
                 "output_sbs96": sum(r["sbs96_count"] for r in reconciliation),
                 "input_indel": sum(r["input_indel"] for r in reconciliation),
                 "output_id83": sum(r["id83_count"] for r in reconciliation),
                 "unclassified_snp": sum(r["snp_unclassified"] for r in reconciliation),
                 "unclassified_indel": sum(r["indel_unclassified"] for r in reconciliation),
                 "source_files": [{"patient_id": file["case_submitter_id"], "file_id": file["file_id"],
                                   "file_size": file["file_size"], "md5sum": file["md5sum"]} for file in included]}
        (output / "run_manifest.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    except Exception:
        (output / "RUN_INCOMPLETE.txt").write_text(
            "Matrix generation did not complete. Inspect the logs and staged input.\n", encoding="utf-8")
        raise
    return output


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--print-selection-only", action="store_true", help="preview without writing output")
    parser.add_argument("--pilot", action="store_true", help="generate a four-file pilot: two COAD and two READ")
    args = parser.parse_args(argv)
    if args.pilot and args.print_selection_only:
        parser.error("--pilot and --print-selection-only cannot be combined")
    try:
        config = load_config(args.config)
        manifest, included, excluded = select_files(config)
        if args.print_selection_only:
            issues = read_csv(config["qc_run"] / "issues.csv")
            decisions = exclusion_rows(excluded, issues)
            print(json.dumps({"qc_run": str(config["qc_run"]), "raw_run": manifest["raw_run"],
                              "output_root": str(config["output_root"]), "included": len(included),
                              "included_by_project": dict(Counter(row["project_id"] for row in included)),
                              "excluded": decisions, "dependency_status": dependency_status()}, indent=2))
        else:
            selected = included
            if args.pilot:
                selected = [row for project in ("TCGA-COAD", "TCGA-READ")
                            for row in sorted((r for r in included if r["project_id"] == project),
                                              key=lambda r: r["case_submitter_id"])[:2]]
            output = run_matrices(config, manifest, selected, excluded,
                                  mode="pilot" if args.pilot else "full")
            print(f"Mutation-context matrices saved in: {output}")
    except (ValueError, OSError, RuntimeError, KeyError, json.JSONDecodeError) as exc:
        parser.exit(1, f"Matrix generation stopped: {exc}\n")


if __name__ == "__main__":
    main()
