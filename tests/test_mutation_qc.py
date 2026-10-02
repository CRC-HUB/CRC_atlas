"""Offline tests for the fixed-subset MAF download and QC workflow."""

import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from src.mutation_qc import (DEFAULT_CONFIG, download_maf, inspect_maf,
                             load_qc_config, run_qc, select_test_files)


HEADER = "\t".join(("NCBI_Build", "Chromosome", "Start_Position", "End_Position",
                    "Variant_Type", "Variant_Classification", "Reference_Allele",
                    "Tumor_Seq_Allele2", "Tumor_Sample_Barcode", "Matched_Norm_Sample_Barcode"))
ROW = "\t".join(("GRCh38", "chr1", "100", "100", "SNP", "Missense_Mutation",
                 "A", "G", "TCGA-AA-3522-01A-01D", "TCGA-AA-3522-10A-01D"))


def sample_file(data):
    return {"file_id": "e1c515f8-a682-4dd2-812d-b2bebb9fbc0c",
            "file_name": "example.maf.gz", "file_size": len(data),
            "md5sum": hashlib.md5(data).hexdigest(), "project_id": "TCGA-COAD",
            "case_submitter_id": "TCGA-AA-3522",
            "primary_tumour_sample_ids": "TCGA-AA-3522-01A",
            "normal_sample_ids": "TCGA-AA-3522-10A"}


class FakeResponse:
    def __init__(self, data):
        self.data = data

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def raise_for_status(self):
        pass

    def iter_content(self, chunk_size):
        yield self.data


class FakeSession:
    def __init__(self, data):
        self.data = data
        self.urls = []

    def get(self, url, *, stream, timeout):
        self.urls.append(url)
        return FakeResponse(self.data)


class MutationQCTests(unittest.TestCase):
    def test_config_and_fixed_selection(self):
        config = load_qc_config(DEFAULT_CONFIG)
        selected = select_test_files(config)
        self.assertEqual(len(selected), 4)
        self.assertEqual(sum(row["file_size"] for row in selected), 44877)
        self.assertEqual({row["project_id"] for row in selected}, {"TCGA-COAD", "TCGA-READ"})
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "phase1.json"
            path.write_text(json.dumps({}), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "mutation_qc"):
                load_qc_config(path)

    def test_verified_download_and_partial_on_bad_md5_or_size(self):
        data = gzip.compress((HEADER + "\n" + ROW + "\n").encode())
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            root.mkdir(exist_ok=True)
            file = sample_file(data)
            downloaded, count, md5 = download_maf(file, root, FakeSession(data))
            self.assertEqual(downloaded.read_bytes(), data)
            self.assertEqual((count, md5), (len(data), file["md5sum"]))
            bad = {**file, "file_id": "other-id", "md5sum": "0" * 32}
            with self.assertRaisesRegex(ValueError, "Size/MD5 mismatch"):
                download_maf(bad, root, FakeSession(data))
            self.assertTrue((root / "other-id" / "example.maf.gz.partial").exists())
            too_small = {**file, "file_id": "third-id", "file_size": len(data) - 1}
            with self.assertRaisesRegex(ValueError, "exceeds expected"):
                download_maf(too_small, root, FakeSession(data))
            self.assertTrue((root / "third-id" / "example.maf.gz.partial").exists())

    def test_maf_columns_rows_barcodes_and_duplicates(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "test.maf.gz"
            file = sample_file(b"x")
            path.write_bytes(gzip.compress(("#comment\n" + HEADER + "\n" + ROW + "\n").encode()))
            summary, issues = inspect_maf(path, file)
            self.assertEqual(summary["qc_status"], "pass")
            self.assertEqual(summary["variant_rows"], 1)
            self.assertEqual(json.loads(summary["variant_type_counts"]), {"SNP": 1})
            self.assertFalse(issues)
            path.write_bytes(gzip.compress((HEADER + "\n" + ROW + "\n" + ROW + "\n").encode()))
            summary, issues = inspect_maf(path, file)
            self.assertEqual(summary["qc_status"], "warning")
            self.assertIn("duplicate_variant", {issue["code"] for issue in issues})
            bad_row = ROW.replace("TCGA-AA-3522-01A-01D", "TCGA-BB-1234-01A-01D")
            path.write_bytes(gzip.compress((HEADER + "\n" + bad_row + "\n").encode()))
            summary, issues = inspect_maf(path, file)
            self.assertEqual(summary["qc_status"], "fail")
            self.assertIn("sample_barcode_mismatch", {issue["code"] for issue in issues})
            path.write_bytes(gzip.compress((HEADER + "\n").encode()))
            summary, issues = inspect_maf(path, file)
            self.assertEqual(summary["variant_rows"], 0)
            self.assertIn("zero_variant_rows", {issue["code"] for issue in issues})
            path.write_bytes(gzip.compress(b"foo\tbar\n1\t2\n"))
            summary, issues = inspect_maf(path, file)
            self.assertEqual(summary["qc_status"], "fail")
            self.assertIn("missing_columns", {issue["code"] for issue in issues})

    def test_run_records_all_four_outcomes_with_fake_downloads(self):
        data = gzip.compress((HEADER + "\n" + ROW + "\n").encode())
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "cohort"
            source.mkdir()
            (source / "source_run.txt").write_text("fake discovery\n", encoding="utf-8")
            config = {"cohort_run": source, "download_root": root / "raw", "results_root": root / "results"}
            selected = [{**sample_file(data), "file_id": f"file-{n}"} for n in range(4)]
            result_dir, summaries = run_qc(config, selected, FakeSession(data))
            self.assertEqual(len(summaries), 4)
            self.assertEqual([r["download_status"] for r in summaries], ["verified"] * 4)
            self.assertTrue((result_dir / "run_manifest.json").exists())
            self.assertTrue((result_dir / "file_qc.csv").exists())
            self.assertTrue((result_dir / "issues.csv").exists())


if __name__ == "__main__":
    unittest.main()
