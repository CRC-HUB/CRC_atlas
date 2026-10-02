"""Harmonize saved GDC inventories by TCGA patient barcode.

From the project folder, run ``python -m src.barcodes`` to use the config file.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

CASE_RE = re.compile(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$")
SAMPLE_RE = re.compile(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-(\d{2})([A-Z])$")
SAMPLE_TYPES = {"01": "Primary Tumor", "02": "Recurrent Tumor", "06": "Metastatic",
                "10": "Blood Derived Normal", "11": "Solid Tissue Normal"}
NORMAL_TYPES = {"Blood Derived Normal", "Solid Tissue Normal"}
PATIENT_COLUMNS = ["project_id", "case_submitter_id", "case_id", "sex_at_birth",
                   "primary_tumour_sample_ids", "normal_sample_ids", "other_sample_ids",
                   "maf_file_count", "maf_file_ids", "review_flag_count", "mapping_status"]
FILE_COLUMNS = ["file_id", "file_name", "project_id", "case_submitter_id",
                "case_in_inventory", "primary_tumour_sample_ids", "normal_sample_ids",
                "other_sample_ids", "file_size", "md5sum", "workflow_type"]
REVIEW_COLUMNS = ["project_id", "case_submitter_id", "file_id", "flag", "detail"]
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "phase1.json"


class BarcodeError(ValueError):
    """Invalid TCGA patient or sample barcode."""


@dataclass(frozen=True)
class SampleBarcode:
    patient_id: str
    sample_type_code: str
    vial: str


@dataclass
class HarmonizationResult:
    patients: list[dict]
    file_links: list[dict]
    review_flags: list[dict]


def parse_case_barcode(barcode: str) -> str:
    """Validate a patient barcode, for example TCGA-AA-3672."""
    if not isinstance(barcode, str) or not CASE_RE.fullmatch(barcode):
        raise BarcodeError(f"Invalid TCGA patient barcode: {barcode!r}")
    return barcode


def parse_sample_barcode(barcode: str) -> SampleBarcode:
    """Parse a sample barcode, for example TCGA-AA-3672-01A."""
    match = SAMPLE_RE.fullmatch(barcode) if isinstance(barcode, str) else None
    if match is None:
        raise BarcodeError(f"Invalid TCGA sample barcode: {barcode!r}")
    return SampleBarcode(*match.groups())


def _project_id(record: dict) -> str:
    project = record.get("project") or {}
    return project.get("project_id", "") if isinstance(project, dict) else ""


def _flag(flags: list[dict], project: str, case: str, file_id: str,
          name: str, detail: str) -> None:
    flags.append({"project_id": project, "case_submitter_id": case,
                  "file_id": file_id, "flag": name, "detail": detail})


def _sample_groups(samples: object, project: str, case: str, file_id: str,
                   flags: list[dict]) -> tuple[str, str, str, set[str]]:
    """Group samples and record barcode/metadata disagreements."""
    groups: dict[str, set[str]] = {"primary": set(), "normal": set(), "other": set()}
    all_ids: set[str] = set()
    if not isinstance(samples, list):
        _flag(flags, project, case, file_id, "invalid_samples", "Samples must be a list")
        samples = []
    for sample in samples:
        if not isinstance(sample, dict):
            _flag(flags, project, case, file_id, "invalid_sample", repr(sample))
            continue
        sample_id = sample.get("submitter_id", "")
        sample_type = sample.get("sample_type", "")
        if not isinstance(sample_id, str):
            sample_id = repr(sample_id)
        all_ids.add(sample_id)
        try:
            parsed = parse_sample_barcode(sample_id)
        except BarcodeError as exc:
            _flag(flags, project, case, file_id, "invalid_sample_barcode", str(exc))
        else:
            if parsed.patient_id != case:
                _flag(flags, project, case, file_id, "sample_parent_mismatch",
                      f"{sample_id} belongs to {parsed.patient_id}")
            expected = SAMPLE_TYPES.get(parsed.sample_type_code)
            if expected is not None and sample_type != expected:
                _flag(flags, project, case, file_id, "sample_type_mismatch",
                      f"{sample_id}: barcode means {expected!r}, metadata says {sample_type!r}")
        group = ("primary" if sample_type == "Primary Tumor" else
                 "normal" if sample_type in NORMAL_TYPES else "other")
        groups[group].add(sample_id)
    return (";".join(sorted(groups["primary"])),
            ";".join(sorted(groups["normal"])),
            ";".join(sorted(groups["other"])), all_ids)


def build_cohort_inventory(cases: list[dict], files: list[dict]) -> HarmonizationResult:
    """Build one patient row per case and one file-link row per file/case pair."""
    flags: list[dict] = []
    case_by_key: dict[tuple[str, str], dict] = {}
    case_samples: dict[tuple[str, str], set[str]] = {}
    patients: list[dict] = []
    files_by_case: dict[tuple[str, str], set[str]] = defaultdict(set)

    for record in cases:
        project, case = _project_id(record), record.get("submitter_id", "")
        if not project or not case:
            raise ValueError(f"Case missing project or submitter ID: {record!r}")
        key = (project, case)
        if key in case_by_key:
            raise ValueError(f"Duplicate case in inventory: {key!r}")
        case_by_key[key] = record
        try:
            parse_case_barcode(case)
        except BarcodeError as exc:
            _flag(flags, project, case, "", "invalid_case_barcode", str(exc))
        primary, normal, other, sample_ids = _sample_groups(
            record.get("samples"), project, case, "", flags)
        case_samples[key] = sample_ids
        if not primary:
            _flag(flags, project, case, "", "no_primary_tumour_sample",
                  "No Primary Tumor sample is listed")
        demographic = record.get("demographic") or {}
        patients.append({
            "project_id": project, "case_submitter_id": case,
            "case_id": record.get("case_id") or record.get("id", ""),
            "sex_at_birth": demographic.get("sex_at_birth", "") if isinstance(demographic, dict) else "",
            "primary_tumour_sample_ids": primary, "normal_sample_ids": normal,
            "other_sample_ids": other,
        })

    file_links: list[dict] = []
    seen_file_ids: set[str] = set()
    for record in files:
        file_id = record.get("file_id") or record.get("id", "")
        if not file_id or file_id in seen_file_ids:
            raise ValueError(f"Missing or duplicate file ID: {file_id!r}")
        seen_file_ids.add(file_id)
        linked_cases = record.get("cases")
        if not isinstance(linked_cases, list) or not linked_cases:
            _flag(flags, "", "", file_id, "file_without_case", "File has no linked case")
            linked_cases = [{}]
        for linked in linked_cases:
            if not isinstance(linked, dict):
                linked = {}
            project, case = _project_id(linked), linked.get("submitter_id", "")
            key = (project, case)
            known = key in case_by_key
            if not known:
                _flag(flags, project, case, file_id, "file_case_not_in_inventory",
                      "File's case was not found in the case inventory")
            else:
                files_by_case[key].add(file_id)
            if case:
                try:
                    parse_case_barcode(case)
                except BarcodeError as exc:
                    _flag(flags, project, case, file_id, "invalid_file_case_barcode", str(exc))
            primary, normal, other, sample_ids = _sample_groups(
                linked.get("samples"), project, case, file_id, flags)
            if known:
                for sample_id in sorted(sample_ids - case_samples[key]):
                    _flag(flags, project, case, file_id, "file_sample_not_in_case_inventory",
                          f"{sample_id} is not listed for the case")
            analysis = record.get("analysis") or {}
            file_links.append({
                "file_id": file_id, "file_name": record.get("file_name", ""),
                "project_id": project, "case_submitter_id": case,
                "case_in_inventory": "yes" if known else "no",
                "primary_tumour_sample_ids": primary, "normal_sample_ids": normal,
                "other_sample_ids": other, "file_size": record.get("file_size", ""),
                "md5sum": record.get("md5sum", ""),
                "workflow_type": analysis.get("workflow_type", "") if isinstance(analysis, dict) else "",
            })

    flag_counts: dict[tuple[str, str], int] = defaultdict(int)
    for flag in flags:
        flag_counts[(flag["project_id"], flag["case_submitter_id"])] += 1
    for row in patients:
        key = (row["project_id"], row["case_submitter_id"])
        maf_ids = sorted(files_by_case[key])
        if not maf_ids:
            _flag(flags, *key, "", "no_maf_file", "No matching MAF file found")
            flag_counts[key] += 1
        elif len(maf_ids) > 1:
            _flag(flags, *key, "", "multiple_maf_files",
                  f"{len(maf_ids)} matching MAF files; none selected automatically")
            flag_counts[key] += 1
        row.update({"maf_file_count": len(maf_ids), "maf_file_ids": ";".join(maf_ids),
                    "review_flag_count": flag_counts[key],
                    "mapping_status": "review" if flag_counts[key] else "mapped"})
    patients.sort(key=lambda row: (row["project_id"], row["case_submitter_id"]))
    file_links.sort(key=lambda row: (row["file_id"], row["project_id"], row["case_submitter_id"]))
    flags.sort(key=lambda row: (row["project_id"], row["case_submitter_id"], row["file_id"], row["flag"]))
    return HarmonizationResult(patients, file_links, flags)


def _write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def run_harmonization(input_run: Path, output_root: Path) -> Path:
    """Read JSON inventories and write a new timestamped, non-overwriting CSV run."""
    input_run = Path(input_run)
    with (input_run / "case_inventory.json").open(encoding="utf-8") as handle:
        cases = json.load(handle)
    with (input_run / "file_inventory.json").open(encoding="utf-8") as handle:
        files = json.load(handle)
    if not isinstance(cases, list) or not isinstance(files, list):
        raise ValueError("Both GDC inventories must be JSON lists")
    result = build_cohort_inventory(cases, files)
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output_run = Path(output_root) / f"run_{run_id}"
    output_run.mkdir(parents=True, exist_ok=False)
    _write_csv(output_run / "patients.csv", PATIENT_COLUMNS, result.patients)
    _write_csv(output_run / "maf_file_links.csv", FILE_COLUMNS, result.file_links)
    _write_csv(output_run / "review_flags.csv", REVIEW_COLUMNS, result.review_flags)
    (output_run / "source_run.txt").write_text(str(input_run.resolve()) + "\n", encoding="utf-8")
    return output_run


def load_run_config(config_path: Path) -> tuple[Path, Path]:
    """Read paths from JSON; relative paths start at the project folder."""
    with Path(config_path).open(encoding="utf-8") as handle:
        shared_config = json.load(handle)
    if not isinstance(shared_config, dict):
        raise ValueError("Phase 1 config must be a JSON object")
    config = shared_config.get("barcode_harmonization")
    if not isinstance(config, dict):
        raise ValueError("barcode_harmonization must be a JSON object in the Phase 1 config")
    input_run = config.get("input_run")
    output_root = config.get("output_root", "data/interim/cohort_harmonization")
    if not isinstance(input_run, str) or not input_run.strip():
        raise ValueError("Barcode config needs a non-empty 'input_run' path")
    if not isinstance(output_root, str) or not output_root.strip():
        raise ValueError("Barcode config needs a non-empty 'output_root' path")
    input_path, output_path = Path(input_run), Path(output_root)
    return (input_path if input_path.is_absolute() else PROJECT_ROOT / input_path,
            output_path if output_path.is_absolute() else PROJECT_ROOT / output_path)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG,
                        help="JSON config file (default: config/phase1.json)")
    parser.add_argument("--input-run", type=Path,
                        help="Override the discovery run folder in the config")
    parser.add_argument("--output-root", type=Path,
                        help="Override the output parent folder in the config")
    args = parser.parse_args()
    config_input, config_output = load_run_config(args.config)
    output_run = run_harmonization(args.input_run or config_input,
                                   args.output_root or config_output)
    print(f"Cohort tables saved in: {output_run}")


if __name__ == "__main__":
    main()
