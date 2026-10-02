"""Offline checks for GDC discovery request construction and pagination."""

import json
import tempfile
import unittest
from pathlib import Path

from src.gdc_api import GDCAPIError, GDCClient, load_config, mutation_file_filters


class FakeResponse:
    def __init__(self, document):
        self.document = document

    def raise_for_status(self):
        pass

    def json(self):
        return self.document


class FakeSession:
    def __init__(self, pages):
        self.pages = pages
        self.requests = []

    def post(self, url, *, json, timeout):
        self.requests.append((url, json, timeout))
        return FakeResponse(self.pages.pop(0))


class GDCAPITests(unittest.TestCase):
    def test_config_builds_coad_read_masked_maf_query(self):
        config = load_config(Path(__file__).resolve().parents[1] / "config/phase1.json")
        filters = mutation_file_filters(config)
        self.assertEqual(filters["content"][0]["content"]["value"], ["TCGA-COAD", "TCGA-READ"])
        self.assertIn(
            {"op": "=", "content": {"field": "files.data_type", "value": "Masked Somatic Mutation"}},
            filters["content"],
        )

    def test_missing_or_invalid_discovery_section(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "phase1.json"
            for document in ({}, {"gdc_discovery": []}):
                path.write_text(json.dumps(document), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "gdc_discovery"):
                    load_config(path)

    def test_discovery_ignores_other_config_section(self):
        project_config = Path(__file__).resolve().parents[1] / "config/phase1.json"
        discovery = load_config(project_config)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "phase1.json"
            path.write_text(json.dumps({"gdc_discovery": discovery,
                                        "barcode_harmonization": "not validated here"}),
                            encoding="utf-8")
            self.assertEqual(load_config(path), discovery)

    def test_pagination_archives_complete_responses(self):
        pages = [
            {"data": {"hits": [{"file_id": "a"}, {"file_id": "b"}], "pagination": {"total": 3}}},
            {"data": {"hits": [{"file_id": "c"}], "pagination": {"total": 3}}},
        ]
        session = FakeSession(pages)
        client = GDCClient(session=session)
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "files"
            hits = client.query_all("files", {}, ["file_id"], page_size=2, archive_dir=archive)
            self.assertEqual([hit["file_id"] for hit in hits], ["a", "b", "c"])
            self.assertEqual([call[1]["from"] for call in session.requests], [0, 2])
            self.assertEqual(len(list(archive.glob("page_*.json"))), 2)

    def test_empty_page_before_total_is_an_error(self):
        session = FakeSession([{"data": {"hits": [], "pagination": {"total": 1}}}])
        with self.assertRaises(GDCAPIError):
            GDCClient(session=session).query_all("cases", {}, ["case_id"])

    def test_api_warnings_are_not_silently_ignored(self):
        session = FakeSession([{
            "data": {"hits": [{"case_id": "a"}], "pagination": {"total": 1}},
            "warnings": {"fields": "unrecognized values: [bad_field]"},
        }])
        with self.assertRaisesRegex(GDCAPIError, "bad_field"):
            GDCClient(session=session).query_all("cases", {}, ["bad_field"])


if __name__ == "__main__":
    unittest.main()
