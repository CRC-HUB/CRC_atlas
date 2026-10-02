"""Download and inspect either four test MAFs or the selected Phase 1 cohort."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import os
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from src.cohort_selection import build_selection, SELECTED_COLUMNS

import requests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "phase1.json"
REQUIRED_COLUMNS = {
    "NCBI_Build", "Chromosome", "Start_Position", "End_Position",
    "Variant_Type", "Variant_Classification", "Reference_Allele",
    "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Matched_Norm_Sample_Barcode",
}
KNOWN_VARIANT_TYPES = {"SNP", "DNP", "TNP", "ONP", "INS", "DEL", "Consolidated"}
KNOWN_CLASSIFICATIONS = {
    "Missense_Mutation", "Nonsense_Mutation", "Silent", "Nonstop_Mutation",
    "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
    "Splice_Site", "Splice_Region", "Translation_Start_Site", "Start_Codon_SNP",
    "Start_Codon_Del", "Start_Codon_Ins", "Stop_Codon_Del", "Stop_Codon_Ins",
    "De_novo_Start_InFrame", "De_novo_Start_OutOfFrame", "RNA", "Intron",
    "IGR", "5'UTR", "3'UTR", "5'Flank", "3'Flank", "Targeted_Region",
}
SUMMARY_COLUMNS = ["file_id", "project_id", "case_submitter_id", "file_name",
                   "expected_bytes", "actual_bytes", "expected_md5", "actual_md5",
                   "download_status", "qc_status", "variant_rows", "builds",
                   "variant_type_counts", "classification_counts", "error_count", "warning_count",
                   "observed_tumour_barcodes", "observed_normal_barcodes", "observed_barcode_pairs"]
ISSUE_COLUMNS = ["file_id", "row_number", "severity", "code", "detail"]


def _path(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else PROJECT_ROOT / path


def load_qc_config(path: Path = DEFAULT_CONFIG) -> dict:
    with Path(path).open(encoding="utf-8") as handle:
        shared = json.load(handle)
    if not isinstance(shared, dict) or not isinstance(shared.get("mutation_qc"), dict):
        raise ValueError("mutation_qc must be a JSON object in the Phase 1 config")
    config = shared["mutation_qc"].copy()
    ids = config.get("test_file_ids")
    if not isinstance(ids, list) or len(ids) != 4 or len(set(ids)) != 4 or not all(
        isinstance(file_id, str) and re.fullmatch(r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}", file_id)
        for file_id in ids
    ):
        raise ValueError("mutation_qc.test_file_ids must contain four distinct file UUIDs")
    limit = config.get("max_file_size_bytes")
    if type(limit) is not int or limit <= 0:
        raise ValueError("mutation_qc.max_file_size_bytes must be a positive integer")
    for key in ("cohort_run", "download_root", "results_root"):
        if not isinstance(config.get(key), str) or not config[key].strip():
            raise ValueError(f"mutation_qc.{key} must be a non-empty path")
        config[key] = _path(config[key])
    return config


def load_full_cohort_config(path: Path = DEFAULT_CONFIG) -> dict:
    """Load the separate cohort settings without requiring the four-file settings."""
    with Path(path).open(encoding="utf-8") as handle:
        shared = json.load(handle)
    section = shared.get("mutation_qc") if isinstance(shared, dict) else None
    full = section.get("full_cohort") if isinstance(section, dict) else None
    if not isinstance(full, dict):
        raise ValueError("mutation_qc.full_cohort must be a JSON object")
    config = full.copy()
    for key in ("selection_run", "download_root", "results_root"):
        if not isinstance(config.get(key), str) or not config[key].strip():
            raise ValueError(f"mutation_qc.full_cohort.{key} must be a non-empty path")
        config[key] = _path(config[key]).resolve()
    limit = config.get("max_file_size_bytes")
    if type(limit) is not int or limit <= 0:
        raise ValueError("mutation_qc.full_cohort.max_file_size_bytes must be a positive integer")
    if config["download_root"] == config["results_root"]:
        raise ValueError("Cohort raw and QC output folders must be separate")
    return config


def _read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def select_test_files(config: dict) -> list[dict]:
    """Cross-check fixed IDs against cohort rows and archived GDC metadata."""
    cohort = config["cohort_run"]
    source = Path((cohort / "source_run.txt").read_text(encoding="utf-8").strip())
    links = _read_csv(cohort / "maf_file_links.csv")
    patients = {(r["project_id"], r["case_submitter_id"]): r
                for r in _read_csv(cohort / "patients.csv")}
    with (source / "file_inventory.json").open(encoding="utf-8") as handle:
        original = json.load(handle)
    metadata = {r["file_id"]: r for r in original}
    selected = []
    for file_id in config["test_file_ids"]:
        matches = [r for r in links if r["file_id"] == file_id]
        if len(matches) != 1 or file_id not in metadata:
            raise ValueError(f"{file_id}: expected one file link and one GDC inventory record")
        link, meta = matches[0], metadata[file_id]
        patient = patients.get((link["project_id"], link["case_submitter_id"]))
        if patient is None or patient["mapping_status"] != "mapped" or patient["maf_file_count"] != "1" or patient["maf_file_ids"] != file_id:
            raise ValueError(f"{file_id}: patient is not an unambiguous one-MAF case")
        if link["case_in_inventory"] != "yes":
            raise ValueError(f"{file_id}: file case is not in the case inventory")
        if (meta.get("access"), meta.get("data_format"), meta.get("experimental_strategy")) != ("open", "MAF", "WXS"):
            raise ValueError(f"{file_id}: expected an open-access WXS MAF")
        name = meta.get("file_name", "")
        if not isinstance(name, str) or Path(name).name != name or not name.endswith(".maf.gz"):
            raise ValueError(f"{file_id}: invalid MAF filename")
        size = meta.get("file_size")
        md5 = meta.get("md5sum", "")
        if (type(size) is not int or size < 1 or size > config["max_file_size_bytes"] or
                str(size) != link["file_size"] or name != link["file_name"] or
                not isinstance(md5, str) or not re.fullmatch(r"[0-9a-fA-F]{32}", md5) or
                md5.lower() != link["md5sum"].lower()):
            raise ValueError(f"{file_id}: unsafe size, checksum, or metadata disagreement")
        linked_cases = meta.get("cases") or []
        if len(linked_cases) != 1 or linked_cases[0].get("submitter_id") != link["case_submitter_id"] or linked_cases[0].get("project", {}).get("project_id") != link["project_id"]:
            raise ValueError(f"{file_id}: GDC case association differs from cohort link")
        selected.append({"file_id": file_id, "file_name": name,
                         "project_id": link["project_id"], "case_submitter_id": link["case_submitter_id"],
                         "primary_tumour_sample_ids": link["primary_tumour_sample_ids"],
                         "normal_sample_ids": link["normal_sample_ids"],
                         "file_size": size, "md5sum": md5.lower()})
    if Counter(r["project_id"] for r in selected) != {"TCGA-COAD": 2, "TCGA-READ": 2}:
        raise ValueError("Test selection must contain two COAD and two READ files")
    return selected


def select_cohort_files(config: dict) -> list[dict]:
    """Rebuild the selection from source metadata and compare every saved field."""
    selection_run = config["selection_run"]
    saved = _read_csv(selection_run / "selected_mafs.csv")
    with (selection_run / "selection_summary.json").open(encoding="utf-8") as handle:
        saved_summary = json.load(handle)
    source_cohort = Path(saved_summary["source_cohort_run"])
    rebuilt = build_selection(source_cohort)
    with (rebuilt.source_discovery_run / "file_inventory.json").open(encoding="utf-8") as handle:
        inventory = {row["file_id"]: row for row in json.load(handle)}
    if (Path(saved_summary["source_discovery_run"]).resolve() != rebuilt.source_discovery_run.resolve()
            or saved_summary.get("total_patients") != len(rebuilt.cohort_decisions)
            or saved_summary.get("selected_by_project") != dict(Counter(r["project_id"] for r in rebuilt.selected_mafs))):
        raise ValueError("Selection summary disagrees with source cohort or discovery run")
    if len(saved) != len(rebuilt.selected_mafs) or len(saved) != 552:
        raise ValueError("Full-cohort selection must contain exactly 552 rows")
    if Counter(r["project_id"] for r in saved) != {"TCGA-COAD": 403, "TCGA-READ": 149}:
        raise ValueError("Full-cohort project counts must be 403 COAD and 149 READ")
    if len({r["file_id"] for r in saved}) != 552 or len({r["case_submitter_id"] for r in saved}) != 552:
        raise ValueError("Selection contains duplicate patient or file IDs")
    expected = {r["file_id"]: r for r in rebuilt.selected_mafs}
    selected = []
    for row in saved:
        authoritative = expected.get(row["file_id"])
        if authoritative is None or any(row.get(key) != str(authoritative[key]) for key in SELECTED_COLUMNS):
            raise ValueError(f"{row.get('file_id')}: saved selection disagrees with source metadata")
        metadata = inventory[row["file_id"]]
        if (metadata.get("data_category") != "Simple Nucleotide Variation" or
                metadata.get("data_type") != "Masked Somatic Mutation"):
            raise ValueError(f"{row['file_id']}: unexpected GDC mutation category or data type")
        size = authoritative["file_size"]
        if size > config["max_file_size_bytes"]:
            raise ValueError(f"{row['file_id']}: file exceeds cohort safety limit")
        if row["tumour_barcode_check_required"] == "yes" and row["case_submitter_id"] != "TCGA-EF-5831":
            raise ValueError(f"{row['file_id']}: unexpected missing file-linked tumour sample")
        if row["tumour_barcode_check_required"] == "no" and not row["file_link_primary_tumour_sample_ids"]:
            raise ValueError(f"{row['file_id']}: missing file-linked tumour sample")
        selected.append({**authoritative,
                         "primary_tumour_sample_ids": row["file_link_primary_tumour_sample_ids"] or row["primary_tumour_sample_ids"],
                         "normal_sample_ids": row["file_link_normal_sample_ids"]})
    return selected


def download_maf(file: dict, raw_run: Path, session: requests.Session | None = None,
                 base_url: str = "https://api.gdc.cancer.gov") -> tuple[Path, int, str]:
    """Stream one file; leave a .partial file on verification failure."""
    folder = raw_run / file["file_id"]
    folder.mkdir(parents=True, exist_ok=True)
    partial = folder / (file["file_name"] + ".partial")
    suffix = 1
    while partial.exists():
        partial = folder / (file["file_name"] + f".partial.{suffix}")
        suffix += 1
    target = folder / file["file_name"]
    md5 = hashlib.md5()
    count = 0
    client = session or requests.Session()
    with client.get(f"{base_url.rstrip('/')}/data/{file['file_id']}", stream=True,
                    timeout=(10, 60)) as response:
        response.raise_for_status()
        with partial.open("xb") as handle:
            for chunk in response.iter_content(chunk_size=8192):
                if not chunk:
                    continue
                count += len(chunk)
                if count > file["file_size"]:
                    raise ValueError(f"Download exceeds expected {file['file_size']} bytes")
                handle.write(chunk)
                md5.update(chunk)
    actual_md5 = md5.hexdigest()
    if count != file["file_size"] or actual_md5 != file["md5sum"]:
        raise ValueError(f"Size/MD5 mismatch: {count} bytes, {actual_md5}; partial file kept at {partial}")
    if target.exists():
        raise ValueError(f"Verified target already exists: {target}")
    partial.rename(target)
    return target, count, actual_md5


def _issue(issues: list[dict], file_id: str, row: int, severity: str, code: str, detail: str) -> None:
    issues.append({"file_id": file_id, "row_number": row or "", "severity": severity,
                   "code": code, "detail": detail})


def _belongs_to_samples(barcode: str, samples: str) -> bool:
    return any(barcode == sample or barcode.startswith(sample + "-")
               for sample in samples.split(";") if sample)


def inspect_maf(path: Path, file: dict) -> tuple[dict, list[dict]]:
    """Inspect a verified gzip MAF without changing or filtering mutation rows."""
    issues: list[dict] = []
    types, classes, builds = Counter(), Counter(), Counter()
    seen: set[tuple[str, ...]] = set()
    tumour_barcodes, normal_barcodes, pairs = set(), set(), set()
    rows = 0
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader((line for line in handle if line.strip() and not line.startswith("#")),
                                delimiter="\t")
        columns = set(reader.fieldnames or [])
        missing = REQUIRED_COLUMNS - columns
        if missing:
            _issue(issues, file["file_id"], 0, "error", "missing_columns", ";".join(sorted(missing)))
        else:
            for row in reader:
                rows += 1
                if None in row:
                    _issue(issues, file["file_id"], rows, "error", "malformed_row", "Too many tab-delimited fields")
                    continue
                if any(value is None for value in row.values()):
                    _issue(issues, file["file_id"], rows, "error", "malformed_row", "Too few tab-delimited fields")
                    continue
                types[row["Variant_Type"]] += 1
                classes[row["Variant_Classification"]] += 1
                builds[row["NCBI_Build"]] += 1
                if row["Variant_Type"] not in KNOWN_VARIANT_TYPES:
                    _issue(issues, file["file_id"], rows, "warning", "unexpected_variant_type", row["Variant_Type"])
                if not row["Variant_Classification"]:
                    _issue(issues, file["file_id"], rows, "warning", "missing_classification", "Empty Variant_Classification")
                elif row["Variant_Classification"] not in KNOWN_CLASSIFICATIONS:
                    _issue(issues, file["file_id"], rows, "warning", "unexpected_classification",
                           row["Variant_Classification"])
                if row["NCBI_Build"] != "GRCh38":
                    _issue(issues, file["file_id"], rows, "error", "unexpected_build", row["NCBI_Build"])
                try:
                    start, end = int(row["Start_Position"]), int(row["End_Position"])
                    if start < 1 or end < start:
                        raise ValueError()
                except (ValueError, TypeError):
                    _issue(issues, file["file_id"], rows, "error", "invalid_position",
                           f"{row['Start_Position']!r}, {row['End_Position']!r}")
                if not row["Chromosome"] or not row["Reference_Allele"] or not row["Tumor_Seq_Allele2"]:
                    _issue(issues, file["file_id"], rows, "error", "missing_variant_field",
                           "Chromosome, reference allele, and tumour alternate allele are required")
                if row["Variant_Type"] == "SNP" and (len(row["Reference_Allele"]) != 1 or
                        len(row["Tumor_Seq_Allele2"]) != 1 or
                        row["Reference_Allele"] not in "ACGT" or
                        row["Tumor_Seq_Allele2"] not in "ACGT" or
                        row["Reference_Allele"] == row["Tumor_Seq_Allele2"]):
                    _issue(issues, file["file_id"], rows, "error", "invalid_snp_alleles",
                           f"{row['Reference_Allele']!r} > {row['Tumor_Seq_Allele2']!r}")
                tumour = row["Tumor_Sample_Barcode"]
                normal = row["Matched_Norm_Sample_Barcode"]
                tumour_barcodes.add(tumour)
                normal_barcodes.add(normal)
                pairs.add((tumour, normal))
                for column, samples in (("Tumor_Sample_Barcode", file["primary_tumour_sample_ids"]),
                                        ("Matched_Norm_Sample_Barcode", file["normal_sample_ids"])):
                    if not _belongs_to_samples(row[column], samples):
                        _issue(issues, file["file_id"], rows, "error", "sample_barcode_mismatch",
                               f"{column}={row[column]!r}; expected sample(s) {samples}")
                key = tuple(row[c] for c in ("Chromosome", "Start_Position", "End_Position",
                                            "Reference_Allele", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode"))
                if key in seen:
                    _issue(issues, file["file_id"], rows, "warning", "duplicate_variant", "Repeated variant and tumour barcode")
                seen.add(key)
    if len(pairs) > 1:
        _issue(issues, file["file_id"], 0, "error", "multiple_barcode_pairs",
               f"Found {len(pairs)} tumour/normal barcode pairs in one MAF")
    if file.get("tumour_barcode_check_required") == "yes":
        _issue(issues, file["file_id"], 0, "warning", "tumour_link_review_required",
               "Tumour sample was absent from file-link metadata; checked against the patient-level primary tumour")
    if rows == 0 and not missing:
        _issue(issues, file["file_id"], 0, "warning", "zero_variant_rows", "MAF has a header but no mutation rows")
    errors = sum(issue["severity"] == "error" for issue in issues)
    warnings = sum(issue["severity"] == "warning" for issue in issues)
    return {"qc_status": "fail" if errors else "warning" if warnings else "pass",
            "variant_rows": rows, "builds": json.dumps(builds, sort_keys=True),
            "variant_type_counts": json.dumps(types, sort_keys=True),
            "classification_counts": json.dumps(classes, sort_keys=True),
            "error_count": errors, "warning_count": warnings,
            "observed_tumour_barcodes": json.dumps(sorted(tumour_barcodes)),
            "observed_normal_barcodes": json.dumps(sorted(normal_barcodes)),
            "observed_barcode_pairs": json.dumps(sorted(pairs))}, issues


def _write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _checkpoint_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    temporary = path.with_name(path.name + ".tmp")
    _write_csv(temporary, fields, rows)
    os.replace(temporary, path)


def _verified_local(path: Path, file: dict) -> tuple[bool, int, str]:
    if not path.is_file():
        return False, 0, ""
    digest = hashlib.md5()
    size = 0
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            size += len(chunk)
            digest.update(chunk)
    md5 = digest.hexdigest()
    return size == file["file_size"] and md5 == file["md5sum"], size, md5


def _new_summary(file: dict) -> dict:
    return {"file_id": file["file_id"], "project_id": file["project_id"],
            "case_submitter_id": file["case_submitter_id"], "file_name": file["file_name"],
            "expected_bytes": file["file_size"], "actual_bytes": "",
            "expected_md5": file["md5sum"], "actual_md5": "",
            "download_status": "not_attempted", "qc_status": "not_run",
            "variant_rows": "", "builds": "", "variant_type_counts": "",
            "classification_counts": "", "error_count": 0, "warning_count": 0,
            "observed_tumour_barcodes": "", "observed_normal_barcodes": "",
            "observed_barcode_pairs": ""}


def run_cohort_qc(config: dict, selected: list[dict], session: requests.Session | None = None,
                  base_url: str = "https://api.gdc.cancer.gov", *, max_files: int | None = None,
                  resume: Path | None = None) -> tuple[Path, list[dict]]:
    """Checkpoint every selected file; a later invocation can verify and resume it."""
    if max_files is not None and (type(max_files) is not int or max_files < 1):
        raise ValueError("--max-files must be a positive integer")
    if resume is None:
        run_id = datetime.now(timezone.utc).strftime("run_%Y%m%dT%H%M%S%fZ")
        results_run = config["results_root"] / run_id
        raw_run = config["download_root"] / run_id
        raw_run.mkdir(parents=True, exist_ok=False)
        results_run.mkdir(parents=True, exist_ok=False)
        manifest = {"mode": "full_cohort", "selection_run": str(config["selection_run"]),
                    "raw_run": str(raw_run), "results_run": str(results_run),
                    "max_file_size_bytes": config["max_file_size_bytes"], "files": selected}
        (results_run / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        summaries = [_new_summary(file) for file in selected]
        issues: list[dict] = []
        _checkpoint_csv(results_run / "file_qc.csv", SUMMARY_COLUMNS, summaries)
        _checkpoint_csv(results_run / "issues.csv", ISSUE_COLUMNS, issues)
    else:
        results_run = Path(resume).resolve()
        if results_run.parent != config["results_root"].resolve():
            raise ValueError("Resume run must be directly inside the configured QC results root")
        with (results_run / "run_manifest.json").open(encoding="utf-8") as handle:
            manifest = json.load(handle)
        if (manifest.get("mode") != "full_cohort" or
                manifest.get("selection_run") != str(config["selection_run"]) or
                manifest.get("results_run") != str(results_run) or
                manifest.get("max_file_size_bytes") != config["max_file_size_bytes"] or
                manifest.get("files") != selected):
            raise ValueError("Resume manifest does not match the current cohort selection/settings")
        raw_run = Path(manifest["raw_run"]).resolve()
        if raw_run.parent != config["download_root"].resolve() or raw_run.name != results_run.name:
            raise ValueError("Resume raw-data path disagrees with configured download root")
        summaries = _read_csv(results_run / "file_qc.csv")
        issues = _read_csv(results_run / "issues.csv")
        if len(summaries) != len(selected) or [r["file_id"] for r in summaries] != [f["file_id"] for f in selected]:
            raise ValueError("Resume QC table does not match the selection manifest")
    processed = 0
    for index, file in enumerate(selected):
        prior = summaries[index]
        target = raw_run / file["file_id"] / file["file_name"]
        try:
            valid, size, md5 = _verified_local(target, file)
        except OSError:
            valid, size, md5 = False, 0, ""
        incomplete_parse = any(issue["file_id"] == file["file_id"] and issue["code"] == "download_or_parse_failed"
                               for issue in issues)
        if (valid and prior["download_status"] == "verified" and
                prior["qc_status"] in ("pass", "warning", "fail") and not incomplete_parse):
            continue
        if max_files is not None and processed >= max_files:
            break
        processed += 1
        issues = [issue for issue in issues if issue["file_id"] != file["file_id"]]
        summary = _new_summary(file)
        try:
            if target.exists() and not valid:
                invalid = target.with_name(target.name + ".invalid")
                suffix = 1
                while invalid.exists():
                    invalid = target.with_name(target.name + f".invalid.{suffix}")
                    suffix += 1
                target.rename(invalid)
            if valid:
                path, actual_bytes, actual_md5 = target, size, md5
            else:
                path, actual_bytes, actual_md5 = download_maf(file, raw_run, session, base_url)
            summary.update(actual_bytes=actual_bytes, actual_md5=actual_md5, download_status="verified")
            qc, file_issues = inspect_maf(path, file)
            summary.update(qc)
            issues.extend(file_issues)
        except (requests.RequestException, OSError, ValueError, csv.Error, UnicodeError, EOFError) as exc:
            _issue(issues, file["file_id"], 0, "error", "download_or_parse_failed", str(exc))
            summary.update(download_status=summary["download_status"] if summary["download_status"] == "verified" else "failed",
                           qc_status="fail", error_count=1)
        summaries[index] = summary
        _checkpoint_csv(results_run / "file_qc.csv", SUMMARY_COLUMNS, summaries)
        _checkpoint_csv(results_run / "issues.csv", ISSUE_COLUMNS, issues)
    return results_run, summaries


def run_qc(config: dict, selected: list[dict], session: requests.Session | None = None,
           base_url: str = "https://api.gdc.cancer.gov") -> tuple[Path, list[dict]]:
    run_id = datetime.now(timezone.utc).strftime("run_%Y%m%dT%H%M%S%fZ")
    raw_run = config["download_root"] / run_id
    results_run = config["results_root"] / run_id
    raw_run.mkdir(parents=True, exist_ok=False)
    results_run.mkdir(parents=True, exist_ok=False)
    (results_run / "run_manifest.json").write_text(json.dumps({
        "cohort_run": str(config["cohort_run"]), "raw_run": str(raw_run),
        "source_discovery_run": (config["cohort_run"] / "source_run.txt").read_text(encoding="utf-8").strip(),
        "files": selected}, indent=2) + "\n", encoding="utf-8")
    summaries, issues = [], []
    for file in selected:
        summary = {"file_id": file["file_id"], "project_id": file["project_id"],
                   "case_submitter_id": file["case_submitter_id"], "file_name": file["file_name"],
                   "expected_bytes": file["file_size"], "actual_bytes": "",
                   "expected_md5": file["md5sum"], "actual_md5": "", "download_status": "failed",
                   "qc_status": "not_run", "variant_rows": "", "builds": "",
                   "variant_type_counts": "", "classification_counts": "",
                   "error_count": 0, "warning_count": 0}
        try:
            path, actual_bytes, actual_md5 = download_maf(file, raw_run, session, base_url)
            summary.update(actual_bytes=actual_bytes, actual_md5=actual_md5, download_status="verified")
            qc, file_issues = inspect_maf(path, file)
            summary.update(qc)
            issues.extend(file_issues)
        except (requests.RequestException, OSError, ValueError, csv.Error, UnicodeError, EOFError) as exc:
            _issue(issues, file["file_id"], 0, "error", "download_or_parse_failed", str(exc))
            summary["qc_status"] = "fail"
            summary["error_count"] += 1
        summaries.append(summary)
        _write_csv(results_run / "file_qc.csv", SUMMARY_COLUMNS, summaries)
        _write_csv(results_run / "issues.csv", ISSUE_COLUMNS, issues)
    return results_run, summaries


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--print-selection-only", action="store_true",
                        help="show the four selected MAFs and stop before downloads")
    parser.add_argument("--cohort", action="store_true", help="use all 552 selected MAFs instead of the four-file test")
    parser.add_argument("--max-files", type=int, metavar="N", help="process at most N unfinished cohort files this invocation")
    parser.add_argument("--resume", type=Path, metavar="RESULTS_RUN", help="resume an existing full-cohort QC results run")
    args = parser.parse_args()
    if not args.cohort and (args.max_files is not None or args.resume is not None):
        parser.error("--max-files and --resume require --cohort")
    if args.max_files is not None and args.max_files < 1:
        parser.error("--max-files must be a positive integer")
    if args.cohort:
        config = load_full_cohort_config(args.config)
        selected = select_cohort_files(config)
        if args.print_selection_only:
            print(json.dumps({"selection_run": str(config["selection_run"]),
                              "selected_files": len(selected),
                              "by_project": dict(Counter(r["project_id"] for r in selected)),
                              "total_expected_bytes": sum(r["file_size"] for r in selected),
                              "tumour_link_review": [r["case_submitter_id"] for r in selected
                                                      if r["tumour_barcode_check_required"] == "yes"]}, indent=2))
            print("Selection only: no files downloaded and no QC run created.")
            return
        results_run, summaries = run_cohort_qc(config, selected, max_files=args.max_files, resume=args.resume)
        print(f"Cohort QC results saved in: {results_run}")
        print(f"Verified downloads: {sum(r['download_status'] == 'verified' for r in summaries)}/{len(summaries)}")
        print(f"QC not yet run: {sum(r['qc_status'] == 'not_run' for r in summaries)}/{len(summaries)}")
        print(f"Files needing review or failed: {sum(r['qc_status'] in ('warning', 'fail') for r in summaries)}")
        return
    config = load_qc_config(args.config)
    selected = select_test_files(config)
    if args.print_selection_only:
        print(json.dumps(selected, indent=2))
        print("Selection only: no files downloaded and no QC run created.")
        return
    results_run, summaries = run_qc(config, selected)
    print(f"QC results saved in: {results_run}")
    print(f"Verified downloads: {sum(r['download_status'] == 'verified' for r in summaries)}/{len(summaries)}")
    print(f"Files passing QC without warnings: {sum(r['qc_status'] == 'pass' for r in summaries)}/{len(summaries)}")
    if any(r["qc_status"] == "fail" for r in summaries):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
