"""Discover TCGA-COAD/READ file and case metadata through the public GDC API.

This module does not download mutation files. The current TCGA masked somatic
MAFs are aliquot-level files; file and case inventories are queried separately
so patient counts are not inferred from file counts.
"""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests


class GDCAPIError(RuntimeError):
    """Raised when a GDC response cannot be used safely."""


def load_config(path: str | Path) -> dict[str, Any]:
    """Read and validate the discovery configuration."""
    with Path(path).open(encoding="utf-8") as handle:
        shared_config = json.load(handle)
    if not isinstance(shared_config, dict):
        raise ValueError("Phase 1 config must be a JSON object")
    config = shared_config.get("gdc_discovery")
    if not isinstance(config, dict):
        raise ValueError("gdc_discovery must be a JSON object in the Phase 1 config")
    if not isinstance(config.get("base_url"), str) or not config["base_url"].startswith("https://"):
        raise ValueError("base_url must be an HTTPS URL")
    if not isinstance(config.get("projects"), list) or not config["projects"]:
        raise ValueError("projects must be a nonempty list")
    if not isinstance(config.get("mutation_file_discovery"), dict):
        raise ValueError("mutation_file_discovery must be a JSON object")
    for key in ("required_file_metadata", "required_case_metadata"):
        if not isinstance(config.get(key), list) or not config[key]:
            raise ValueError(f"{key} must be a nonempty list")
    return config


def _in_filter(field: str, values: list[str]) -> dict[str, Any]:
    return {"op": "in", "content": {"field": field, "value": values}}


def mutation_file_filters(config: dict[str, Any]) -> dict[str, Any]:
    """Build the file query from the project and MAF criteria in the config."""
    criteria = config["mutation_file_discovery"]
    clauses = [_in_filter("cases.project.project_id", config["projects"])]
    for field, value in criteria.items():
        if value is not None and value != "":
            clauses.append({"op": "=", "content": {"field": f"files.{field}", "value": value}})
    return {"op": "and", "content": clauses}


def case_filters(config: dict[str, Any]) -> dict[str, Any]:
    """Select cases in the same two TCGA projects."""
    return _in_filter("project.project_id", config["projects"])


class GDCClient:
    """Small paginated client for GDC's public search endpoints."""

    def __init__(
        self,
        base_url: str = "https://api.gdc.cancer.gov",
        *,
        session: requests.Session | None = None,
        timeout: int = 30,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.session = session or requests.Session()
        self.timeout = timeout

    def query_all(
        self,
        endpoint: str,
        filters: dict[str, Any],
        fields: list[str],
        *,
        page_size: int = 500,
        archive_dir: str | Path | None = None,
    ) -> list[dict[str, Any]]:
        """Return all hits and optionally archive every complete API response.

        Each archived page includes its exact request payload, timestamp, and
        unmodified JSON response. A new archive directory should be used for
        each run so earlier discovery results remain intact.
        """
        if endpoint not in {"files", "cases"}:
            raise ValueError("endpoint must be 'files' or 'cases'")
        if page_size < 1:
            raise ValueError("page_size must be positive")
        if not fields:
            raise ValueError("fields must not be empty")

        archive_path = Path(archive_dir) if archive_dir is not None else None
        if archive_path is not None:
            archive_path.mkdir(parents=True, exist_ok=False)

        hits: list[dict[str, Any]] = []
        offset = 0
        page_number = 0
        total: int | None = None
        while total is None or offset < total:
            payload = {
                "filters": filters,
                "format": "json",
                "fields": ",".join(dict.fromkeys(fields)),
                "from": offset,
                "size": page_size,
            }
            url = f"{self.base_url}/{endpoint}"
            try:
                response = self.session.post(url, json=payload, timeout=self.timeout)
                response.raise_for_status()
                document = response.json()
            except (requests.RequestException, ValueError) as exc:
                raise GDCAPIError(f"GDC {endpoint} query failed at offset {offset}: {exc}") from exc

            if not isinstance(document, dict) or not isinstance(document.get("data"), dict):
                raise GDCAPIError(f"GDC {endpoint} returned an unexpected response at offset {offset}")
            if document.get("warnings"):
                raise GDCAPIError(f"GDC {endpoint} query returned warnings: {document['warnings']}")
            data = document["data"]
            page_hits = data.get("hits")
            pagination = data.get("pagination")
            if not isinstance(page_hits, list) or not isinstance(pagination, dict):
                raise GDCAPIError(f"GDC {endpoint} response lacks hits or pagination")
            reported_total = pagination.get("total")
            if not isinstance(reported_total, int) or reported_total < 0:
                raise GDCAPIError(f"GDC {endpoint} response lacks a valid total")
            if total is None:
                total = reported_total
            elif total != reported_total:
                raise GDCAPIError("GDC result count changed during pagination; rerun discovery")
            if not page_hits and offset < total:
                raise GDCAPIError(f"GDC {endpoint} returned an empty page before all results arrived")
            if not all(isinstance(hit, dict) for hit in page_hits):
                raise GDCAPIError(f"GDC {endpoint} returned a malformed hit")

            if archive_path is not None:
                page_number += 1
                record = {
                    "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                    "url": url,
                    "request": payload,
                    "response": document,
                }
                (archive_path / f"page_{page_number:04d}.json").write_text(
                    json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
                )
            hits.extend(page_hits)
            offset += len(page_hits)

        return hits


def run_discovery(
    config_path: str | Path,
    output_dir: str | Path,
    *,
    page_size: int = 500,
    client: GDCClient | None = None,
    print_queries_only: bool = False,
) -> tuple[Path, list[dict[str, Any]], list[dict[str, Any]]]:
    """Query and save inventories, or only print the file query for debugging."""
    config = load_config(config_path)
    client = client or GDCClient(config["base_url"])
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    run_dir = Path(output_dir) / f"run_{run_id}"

    file_fields = list(dict.fromkeys([
        *config["required_file_metadata"],
        "access", "data_category", "data_type", "data_format",
        "experimental_strategy",
    ]))
    case_fields = list(dict.fromkeys(config["required_case_metadata"]))

    file_filters = mutation_file_filters(config)
    file_archive_dir = run_dir / "files"
    case_filter_values = case_filters(config)
    case_archive_dir = run_dir / "cases"

    print("GDC file query parameters:")
    print(json.dumps({
        "url": f"{client.base_url}/files",
        "endpoint": "files",
        "filters": file_filters,
        "fields": file_fields,
        "page_size": page_size,
        "timeout_seconds": client.timeout,
        "archive_dir": str(file_archive_dir),
    }, indent=2, ensure_ascii=False))

    print("GDC case query parameters:")
    print(json.dumps({
        "url": f"{client.base_url}/cases",
        "endpoint": "cases",
        "filters": case_filter_values,
        "fields": case_fields,
        "page_size": page_size,
        "timeout_seconds": client.timeout,
        "archive_dir": str(case_archive_dir),
    }, indent=2, ensure_ascii=False))

    if print_queries_only:
        return run_dir, [], []

    run_dir.mkdir(parents=True, exist_ok=False)
    (run_dir / "config.json").write_text(
        json.dumps(config, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    files = client.query_all(
        "files", file_filters, file_fields,
        page_size=page_size, archive_dir=file_archive_dir,
    )
    cases = client.query_all(
        "cases", case_filter_values, case_fields,
        page_size=page_size, archive_dir=case_archive_dir,
    )
    (run_dir / "file_inventory.json").write_text(
        json.dumps(files, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (run_dir / "case_inventory.json").write_text(
        json.dumps(cases, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return run_dir, files, cases


def main() -> None:
    parser = argparse.ArgumentParser(description="Inventory GDC COAD/READ MAF files and cases")
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config/phase1.json")
    parser.add_argument("--out", type=Path, default=Path("data/raw/gdc_discovery"))
    parser.add_argument("--page-size", type=int, default=500)
    parser.add_argument(
        "--print-queries-only", "--print-file-query-only",
        dest="print_queries_only",
        action="store_true",
        help="print both query definitions and stop before making API requests",
    )
    args = parser.parse_args()
    run_dir, files, cases = run_discovery(
        args.config,
        args.out,
        page_size=args.page_size,
        print_queries_only=args.print_queries_only,
    )
    if args.print_queries_only:
        print("Debug stop: neither the files nor cases API query was sent.")
        return
    print(f"GDC inventory saved to {run_dir}")
    print(f"MAF files: {len(files)}; cases: {len(cases)}")


if __name__ == "__main__":
    main()
