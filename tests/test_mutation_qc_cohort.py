"""Offline checks for full-cohort preflight, row QC, and resumable downloads."""

import csv
import gzip
import hashlib
import json
import io
import tempfile
import unittest
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from src.mutation_qc import (DEFAULT_CONFIG, inspect_maf, load_full_cohort_config,
                             main, run_cohort_qc, select_cohort_files)
from tests.test_mutation_qc import HEADER, ROW, FakeResponse, sample_file


def gz(rows):
    return gzip.compress((HEADER + "\n" + "\n".join(rows) + "\n").encode())


class MappedSession:
    def __init__(self, payloads):
        self.payloads = payloads
        self.urls = []

    def get(self, url, *, stream, timeout):
        self.urls.append(url)
        return FakeResponse(self.payloads[url.rsplit("/", 1)[-1]])


class InterruptedSession(MappedSession):
    def get(self, url, *, stream, timeout):
        if url.endswith("/second-file"):
            raise KeyboardInterrupt("simulated interruption")
        return super().get(url, stream=stream, timeout=timeout)


class CohortQCTests(unittest.TestCase):
    def test_saved_selection_preflight_and_read_only_preview(self):
        config = load_full_cohort_config(DEFAULT_CONFIG)
        selected = select_cohort_files(config)
        self.assertEqual(len(selected), 552)
        self.assertEqual(len({r["file_id"] for r in selected}), 552)
        self.assertEqual(len({r["case_submitter_id"] for r in selected}), 552)
        self.assertEqual(Counter(r["project_id"] for r in selected),
                         {"TCGA-COAD": 403, "TCGA-READ": 149})
        self.assertEqual([r["case_submitter_id"] for r in selected
                          if r["tumour_barcode_check_required"] == "yes"], ["TCGA-EF-5831"])
        with patch("src.mutation_qc.requests.Session", side_effect=AssertionError("network")):
            with patch("sys.argv", ["mutation_qc", "--cohort", "--print-selection-only"]):
                with patch("src.mutation_qc.run_cohort_qc", side_effect=AssertionError("run created")):
                    with redirect_stdout(io.StringIO()):
                        main()

    def test_missing_and_invalid_full_config(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "config.json"
            path.write_text(json.dumps({"mutation_qc": {}}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "full_cohort"):
                load_full_cohort_config(path)
            path.write_text(json.dumps({"mutation_qc": {"full_cohort": {
                "selection_run": "x", "download_root": "a", "results_root": "b",
                "max_file_size_bytes": 0}}}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "max_file_size_bytes"):
                load_full_cohort_config(path)

    def test_tampered_selection_rejected_before_download(self):
        config = load_full_cohort_config(DEFAULT_CONFIG)
        original = config["selection_run"]
        with tempfile.TemporaryDirectory() as temp:
            copy = Path(temp)
            for name in ("selected_mafs.csv", "selection_summary.json"):
                (copy / name).write_bytes((original / name).read_bytes())
            with (copy / "selected_mafs.csv").open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            rows[0]["md5sum"] = "0" * 32
            with (copy / "selected_mafs.csv").open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            with self.assertRaisesRegex(ValueError, "disagrees"):
                select_cohort_files({**config, "selection_run": copy})

    def test_barcodes_rows_exception_and_build(self):
        file = sample_file(b"x")
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "test.maf.gz"
            path.write_bytes(gz([ROW]))
            qc, issues = inspect_maf(path, file)
            self.assertEqual(qc["qc_status"], "pass")
            self.assertEqual(json.loads(qc["observed_tumour_barcodes"]), ["TCGA-AA-3522-01A-01D"])
            self.assertEqual(len(json.loads(qc["observed_barcode_pairs"])), 1)
            swapped = ROW.replace("TCGA-AA-3522-01A-01D", "X").replace(
                "TCGA-AA-3522-10A-01D", "TCGA-AA-3522-01A-01D").replace("X", "TCGA-AA-3522-10A-01D")
            path.write_bytes(gz([swapped]))
            qc, issues = inspect_maf(path, file)
            self.assertEqual(qc["qc_status"], "fail")
            self.assertIn("sample_barcode_mismatch", {r["code"] for r in issues})
            path.write_bytes(gz([ROW, ROW.replace("01A-01D", "01A-02D")]))
            qc, issues = inspect_maf(path, file)
            self.assertIn("multiple_barcode_pairs", {r["code"] for r in issues})
            path.write_bytes(gz([ROW.replace("GRCh38", "GRCh37").replace("\tA\tG\t", "\tA\tA\t")]))
            qc, issues = inspect_maf(path, file)
            self.assertTrue({"unexpected_build", "invalid_snp_alleles"}.issubset({r["code"] for r in issues}))
            path.write_bytes(gz([ROW.rsplit("\t", 1)[0]]))
            qc, issues = inspect_maf(path, file)
            self.assertIn("malformed_row", {r["code"] for r in issues})
            ef = {**file, "case_submitter_id": "TCGA-EF-5831",
                  "primary_tumour_sample_ids": "TCGA-EF-5831-01A",
                  "normal_sample_ids": "TCGA-EF-5831-10A",
                  "tumour_barcode_check_required": "yes"}
            ef_row = ROW.replace("TCGA-AA-3522", "TCGA-EF-5831")
            path.write_bytes(gz([ef_row]))
            qc, issues = inspect_maf(path, ef)
            self.assertEqual(qc["qc_status"], "warning")
            self.assertIn("tumour_link_review_required", {r["code"] for r in issues})

    def test_checkpoint_resume_and_preserved_partial(self):
        payload = gz([ROW])
        file1 = sample_file(payload)
        file2 = {**file1, "file_id": "second-file"}
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            config = {"selection_run": root / "selection", "download_root": root / "raw",
                      "results_root": root / "results", "max_file_size_bytes": 4000000}
            files = [file1, file2]
            first = MappedSession({file1["file_id"]: payload})
            run, rows = run_cohort_qc(config, files, first, max_files=1)
            self.assertEqual([r["download_status"] for r in rows], ["verified", "not_attempted"])
            self.assertEqual(len(first.urls), 1)
            bad = MappedSession({file2["file_id"]: b"bad"})
            run2, rows = run_cohort_qc(config, files, bad, resume=run)
            self.assertEqual(run, run2)
            self.assertEqual(len(bad.urls), 1)
            self.assertEqual(rows[1]["download_status"], "failed")
            self.assertTrue((root / "raw" / run.name / file2["file_id"] / "example.maf.gz.partial").exists())
            good = MappedSession({file2["file_id"]: payload})
            _, rows = run_cohort_qc(config, files, good, resume=run)
            self.assertEqual(len(good.urls), 1)
            self.assertEqual([r["download_status"] for r in rows], ["verified", "verified"])
            self.assertTrue((root / "raw" / run.name / file2["file_id"] / "example.maf.gz.partial").exists())
            with (run / "file_qc.csv").open(newline="", encoding="utf-8") as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 2)
            with (run / "issues.csv").open(newline="", encoding="utf-8") as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 0)

    def test_interruption_and_corrupt_local_file_rechecked_on_resume(self):
        payload = gz([ROW])
        files = [sample_file(payload), {**sample_file(payload), "file_id": "second-file"}]
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            config = {"selection_run": root / "selection", "download_root": root / "raw",
                      "results_root": root / "results", "max_file_size_bytes": 4000000}
            with self.assertRaises(KeyboardInterrupt):
                run_cohort_qc(config, files, InterruptedSession({files[0]["file_id"]: payload}))
            runs = list((root / "results").iterdir())
            self.assertEqual(len(runs), 1)
            run = runs[0]
            with (run / "file_qc.csv").open(newline="", encoding="utf-8") as handle:
                self.assertEqual([r["download_status"] for r in csv.DictReader(handle)],
                                 ["verified", "not_attempted"])
            target = root / "raw" / run.name / files[0]["file_id"] / files[0]["file_name"]
            target.write_bytes(b"corrupted local copy")
            session = MappedSession({f["file_id"]: payload for f in files})
            _, rows = run_cohort_qc(config, files, session, resume=run)
            self.assertEqual(len(session.urls), 2)
            self.assertEqual([r["download_status"] for r in rows], ["verified", "verified"])
            self.assertTrue(target.with_name(target.name + ".invalid").exists())
            self.assertEqual(target.read_bytes(), payload)


if __name__ == "__main__":
    unittest.main()
