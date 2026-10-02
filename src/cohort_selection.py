"""Select patients with exactly one GDC MAF; leave ambiguous cases pending."""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "phase1.json"
UUID_RE = re.compile(r"[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}")
MD5_RE = re.compile(r"[0-9a-fA-F]{32}")
SELECTED_COLUMNS = [
    "project_id", "case_submitter_id", "case_id", "file_id", "file_name",
    "file_size", "md5sum", "primary_tumour_sample_ids", "normal_sample_ids",
    "file_link_primary_tumour_sample_ids", "file_link_normal_sample_ids",
    "tumour_barcode_check_required", "selection_reason",
]
DECISION_COLUMNS = [
    "project_id", "case_submitter_id", "case_id", "maf_file_count",
    "maf_file_ids", "decision", "reason", "tumour_barcode_check_required",
]


@dataclass
class SelectionResult:
    selected_mafs: list[dict]
    cohort_decisions: list[dict]
    source_discovery_run: Path


def _project_path(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else PROJECT_ROOT / path


def load_selection_config(path: Path = DEFAULT_CONFIG) -> dict:
    """Read only the cohort_selection section of the shared Phase 1 JSON."""
    with Path(path).open(encoding="utf-8") as handle:
        shared = json.load(handle)
    if not isinstance(shared, dict) or not isinstance(shared.get("cohort_selection"), dict):
        raise ValueError("cohort_selection must be a JSON object in the Phase 1 config")
    section = shared["cohort_selection"]
    paths = {}
    for key in ("cohort_run", "output_root"):
        value = section.get(key)
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"cohort_selection.{key} must be a non-empty path")
        paths[key] = _project_path(value)
    return paths


def _read_csv(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _sample_set(value: str) -> set[str]:
    return {item for item in value.split(";") if item}


def _metadata_matches(link: dict, file: dict) -> None:
    file_id = link["file_id"]
    if not UUID_RE.fullmatch(file_id) or file.get("file_id") != file_id:
        raise ValueError(f"{file_id}: invalid or conflicting file UUID")
    if (file.get("access"), file.get("data_format"), file.get("experimental_strategy")) != ("open", "MAF", "WXS"):
        raise ValueError(f"{file_id}: expected an open-access WXS MAF")
    name = file.get("file_name")
    if not isinstance(name, str) or not name.endswith(".maf.gz") or Path(name).name != name:
        raise ValueError(f"{file_id}: invalid MAF filename")
    size, md5 = file.get("file_size"), file.get("md5sum")
    if (type(size) is not int or size < 1 or str(size) != link["file_size"] or
            not isinstance(md5, str) or not MD5_RE.fullmatch(md5) or
            md5.lower() != link["md5sum"].lower() or name != link["file_name"]):
        raise ValueError(f"{file_id}: filename, size, or MD5 differs from the file link")
    cases = file.get("cases")
    linked = cases[0] if isinstance(cases, list) and len(cases) == 1 and isinstance(cases[0], dict) else {}
    linked_project = linked.get("project") if isinstance(linked, dict) else None
    if (not linked or linked.get("submitter_id") != link["case_submitter_id"] or
            not isinstance(linked_project, dict) or
            linked_project.get("project_id") != link["project_id"]):
        raise ValueError(f"{file_id}: GDC case association differs from the file link")


def build_selection(cohort_run: Path) -> SelectionResult:
    """Select unambiguous one-MAF patients from saved metadata only."""
    cohort_run = Path(cohort_run)
    source_text = (cohort_run / "source_run.txt").read_text(encoding="utf-8").strip()
    if not source_text:
        raise ValueError("source_run.txt does not identify the discovery run")
    discovery_run = Path(source_text)
    patients = _read_csv(cohort_run / "patients.csv")
    links = _read_csv(cohort_run / "maf_file_links.csv")
    with (discovery_run / "file_inventory.json").open(encoding="utf-8") as handle:
        file_inventory = json.load(handle)
    if not isinstance(file_inventory, list):
        raise ValueError("GDC file inventory must be a JSON list")

    metadata = {}
    for file in file_inventory:
        file_id = file.get("file_id") if isinstance(file, dict) else None
        if not file_id or file_id in metadata:
            raise ValueError(f"Missing or duplicate GDC file ID: {file_id!r}")
        metadata[file_id] = file
    links_by_case: dict[tuple[str, str], list[dict]] = defaultdict(list)
    seen_link_ids = set()
    for link in links:
        file_id = link["file_id"]
        if file_id in seen_link_ids:
            raise ValueError(f"File appears in multiple cohort links: {file_id}")
        seen_link_ids.add(file_id)
        links_by_case[(link["project_id"], link["case_submitter_id"])].append(link)

    selected, decisions = [], []
    seen_cases = set()
    for patient in patients:
        project, case = patient["project_id"], patient["case_submitter_id"]
        key = (project, case)
        if not project or not case or key in seen_cases:
            raise ValueError(f"Missing or duplicate patient key: {key!r}")
        seen_cases.add(key)
        try:
            count = int(patient["maf_file_count"])
        except (ValueError, TypeError) as exc:
            raise ValueError(f"{key}: invalid maf_file_count") from exc
        ids = [item for item in patient["maf_file_ids"].split(";") if item]
        case_links = links_by_case.get(key, [])
        if (count < 0 or len(ids) != count or len(set(ids)) != count or
                len(case_links) != count or {r["file_id"] for r in case_links} != set(ids)):
            raise ValueError(f"{key}: patient MAF count/IDs disagree with file links")
        decision = {"project_id": project, "case_submitter_id": case,
                    "case_id": patient["case_id"], "maf_file_count": count,
                    "maf_file_ids": patient["maf_file_ids"],
                    "tumour_barcode_check_required": "no"}
        if count == 0:
            decision.update(decision="no_matching_maf",
                            reason="No MAF matched the current GDC discovery filters")
        elif count > 1:
            decision.update(decision="pending_multiple_mafs",
                            reason="Multiple MAFs; selection deferred for professor review")
        else:
            link = case_links[0]
            file_id = ids[0]
            if patient["mapping_status"] != "mapped" or link["case_in_inventory"] != "yes":
                raise ValueError(f"{key}: unique MAF has unresolved harmonization flags")
            file = metadata.get(file_id)
            if file is None:
                raise ValueError(f"{file_id}: missing from GDC file inventory")
            _metadata_matches(link, file)
            patient_primary = _sample_set(patient["primary_tumour_sample_ids"])
            patient_normal = _sample_set(patient["normal_sample_ids"])
            link_primary = _sample_set(link["primary_tumour_sample_ids"])
            link_normal = _sample_set(link["normal_sample_ids"])
            if not patient_primary or not link_primary.issubset(patient_primary) or not link_normal.issubset(patient_normal):
                raise ValueError(f"{file_id}: sample IDs disagree with patient inventory")
            check_required = not link_primary
            decision.update(decision="selected_single_maf",
                            reason="Unique MAF; tumour barcode needs file-level QC" if check_required else "Unique MAF linked to patient",
                            tumour_barcode_check_required="yes" if check_required else "no")
            selected.append({
                "project_id": project, "case_submitter_id": case,
                "case_id": patient["case_id"], "file_id": file_id,
                "file_name": file["file_name"], "file_size": file["file_size"],
                "md5sum": file["md5sum"].lower(),
                "primary_tumour_sample_ids": patient["primary_tumour_sample_ids"],
                "normal_sample_ids": patient["normal_sample_ids"],
                "file_link_primary_tumour_sample_ids": link["primary_tumour_sample_ids"],
                "file_link_normal_sample_ids": link["normal_sample_ids"],
                "tumour_barcode_check_required": "yes" if check_required else "no",
                "selection_reason": decision["reason"],
            })
        decisions.append(decision)
    if set(links_by_case) - seen_cases:
        raise ValueError("File links contain patients absent from patients.csv")
    selected.sort(key=lambda r: (r["project_id"], r["case_submitter_id"]))
    decisions.sort(key=lambda r: (r["project_id"], r["case_submitter_id"]))
    return SelectionResult(selected, decisions, discovery_run)


def _write_csv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def selection_summary(result: SelectionResult, cohort_run: Path) -> dict:
    return {"source_cohort_run": str(Path(cohort_run).resolve()),
            "source_discovery_run": str(result.source_discovery_run.resolve()),
            "total_patients": len(result.cohort_decisions),
            "decision_counts": dict(sorted(Counter(row["decision"] for row in result.cohort_decisions).items())),
            "selected_by_project": dict(sorted(Counter(row["project_id"] for row in result.selected_mafs).items())),
            "tumour_barcode_checks_required": sum(row["tumour_barcode_check_required"] == "yes"
                                                   for row in result.selected_mafs)}


def write_selection(result: SelectionResult, cohort_run: Path, output_root: Path) -> Path:
    run_id = datetime.now(timezone.utc).strftime("run_%Y%m%dT%H%M%S%fZ")
    output = Path(output_root) / run_id
    output.mkdir(parents=True, exist_ok=False)
    _write_csv(output / "selected_mafs.csv", SELECTED_COLUMNS, result.selected_mafs)
    _write_csv(output / "cohort_decisions.csv", DECISION_COLUMNS, result.cohort_decisions)
    summary = selection_summary(result, cohort_run)
    summary["created_at_utc"] = datetime.now(timezone.utc).isoformat()
    (output / "selection_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--cohort-run", type=Path, help="Override the saved cohort run")
    parser.add_argument("--output-root", type=Path, help="Override the output folder")
    parser.add_argument("--print-selection-only", action="store_true",
                        help="print counts and flagged cases without writing files")
    args = parser.parse_args()
    config = load_selection_config(args.config)
    cohort_run = args.cohort_run or config["cohort_run"]
    result = build_selection(cohort_run)
    if args.print_selection_only:
        print(json.dumps(selection_summary(result, cohort_run), indent=2))
        for row in result.selected_mafs:
            if row["tumour_barcode_check_required"] == "yes":
                print(f"Tumour barcode check required: {row['case_submitter_id']} / {row['file_id']}")
        print("Selection only: no output files written and no data downloaded.")
        return
    output = write_selection(result, cohort_run, args.output_root or config["output_root"])
    print(f"Selection tables saved in: {output}")
    print(f"Selected MAF candidates: {len(result.selected_mafs)}; no data downloaded.")


if __name__ == "__main__":
    main()
