"""Offline tests for TCGA barcode parsing and GDC inventory harmonization."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

from src.barcodes import (BarcodeError, PROJECT_ROOT, build_cohort_inventory,
                          load_run_config,
                          parse_case_barcode, parse_sample_barcode,
                          run_harmonization)


def case_record(patient="TCGA-AA-3672"):
    return {"case_id": "case-uuid", "submitter_id": patient,
            "project": {"project_id": "TCGA-COAD"},
            "samples": [{"submitter_id": patient + "-01A", "sample_type": "Primary Tumor"},
                        {"submitter_id": patient + "-10A", "sample_type": "Blood Derived Normal"}],
            "demographic": {"sex_at_birth": "female"}}


def file_record(file_id="file-1", patient="TCGA-AA-3672"):
    return {"file_id": file_id, "file_name": file_id + ".maf.gz",
            "cases": [{"submitter_id": patient,
                       "project": {"project_id": "TCGA-COAD"},
                       "samples": [{"submitter_id": patient + "-01A", "sample_type": "Primary Tumor"},
                                   {"submitter_id": patient + "-10A", "sample_type": "Blood Derived Normal"}]}]}


class BarcodeTests(unittest.TestCase):
    def test_config_paths_and_validation(self):
        with tempfile.TemporaryDirectory() as temp:
            config_path = Path(temp) / "phase1.json"
            config_path.write_text(json.dumps({"barcode_harmonization": {
                "input_run": "data/raw/example", "output_root": "data/interim/example"}}),
                                   encoding="utf-8")
            self.assertEqual(load_run_config(config_path),
                             (PROJECT_ROOT / "data/raw/example",
                              PROJECT_ROOT / "data/interim/example"))
            config_path.write_text(json.dumps({"barcode_harmonization": {
                "output_root": "data/interim/example"}}),
                                   encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "input_run"):
                load_run_config(config_path)
            for document in ({}, {"barcode_harmonization": []}):
                config_path.write_text(json.dumps(document), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "barcode_harmonization"):
                    load_run_config(config_path)

    def test_parse_barcodes(self):
        self.assertEqual(parse_case_barcode("TCGA-AA-3672"), "TCGA-AA-3672")
        sample = parse_sample_barcode("TCGA-AA-3672-01A")
        self.assertEqual((sample.patient_id, sample.sample_type_code, sample.vial),
                         ("TCGA-AA-3672", "01", "A"))
        with self.assertRaises(BarcodeError):
            parse_sample_barcode("TCGA-AA-3672")

    def test_mapping_and_review_flags(self):
        cases = [case_record(), case_record("TCGA-BB-1234")]
        files = [file_record("file-1"), file_record("file-2")]
        result = build_cohort_inventory(cases, files)
        self.assertEqual(len(result.patients), 2)
        self.assertEqual(len(result.file_links), 2)
        by_case = {row["case_submitter_id"]: row for row in result.patients}
        self.assertEqual(by_case["TCGA-AA-3672"]["maf_file_count"], 2)
        self.assertEqual(by_case["TCGA-BB-1234"]["maf_file_count"], 0)
        self.assertEqual(by_case["TCGA-AA-3672"]["mapping_status"], "review")
        self.assertEqual({row["flag"] for row in result.review_flags},
                         {"multiple_maf_files", "no_maf_file"})

    def test_sample_and_file_mismatches_are_not_silently_accepted(self):
        record = file_record()
        record["cases"][0]["samples"][0]["submitter_id"] = "TCGA-BB-1234-01A"
        result = build_cohort_inventory([case_record()], [record])
        flags = {row["flag"] for row in result.review_flags}
        self.assertIn("sample_parent_mismatch", flags)
        self.assertIn("file_sample_not_in_case_inventory", flags)

    def test_cli_writer_creates_readable_tables(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source"
            source.mkdir()
            (source / "case_inventory.json").write_text(json.dumps([case_record()]), encoding="utf-8")
            (source / "file_inventory.json").write_text(json.dumps([file_record()]), encoding="utf-8")
            output = run_harmonization(source, root / "out")
            with (output / "patients.csv").open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["mapping_status"], "mapped")
            self.assertTrue((output / "maf_file_links.csv").exists())
            self.assertTrue((output / "review_flags.csv").exists())
            self.assertEqual((output / "source_run.txt").read_text(encoding="utf-8").strip(),
                             str(source.resolve()))


if __name__ == "__main__":
    unittest.main()
