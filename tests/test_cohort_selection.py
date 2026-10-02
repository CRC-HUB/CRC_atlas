"""Offline checks for metadata-only MAF cohort selection."""

import csv
import json
import tempfile
import unittest
from pathlib import Path

from src.cohort_selection import (DECISION_COLUMNS, SELECTED_COLUMNS,
                                  build_selection, load_selection_config,
                                  selection_summary, write_selection)


IDS = [f"00000000-0000-4000-8000-{number:012d}" for number in range(4)]
MD5 = "a" * 32


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def fixture(root):
    cohort, discovery = root / "cohort", root / "discovery"
    cohort.mkdir()
    discovery.mkdir()
    (cohort / "source_run.txt").write_text(str(discovery) + "\n", encoding="utf-8")
    cases = ["TCGA-AA-0001", "TCGA-AA-0002", "TCGA-AA-0003", "TCGA-AA-0004"]
    patients, links, files = [], [], []
    for index, case in enumerate(cases):
        file_ids = [IDS[0]] if index == 0 else IDS[1:3] if index == 1 else [] if index == 2 else [IDS[3]]
        patients.append({"project_id": "TCGA-COAD", "case_submitter_id": case,
                         "case_id": f"case-{index}", "maf_file_count": str(len(file_ids)),
                         "maf_file_ids": ";".join(file_ids),
                         "mapping_status": "mapped" if len(file_ids) == 1 else "review",
                         "primary_tumour_sample_ids": case + "-01A",
                         "normal_sample_ids": case + "-10A"})
        for file_id in file_ids:
            name = file_id + ".maf.gz"
            links.append({"project_id": "TCGA-COAD", "case_submitter_id": case,
                          "file_id": file_id, "file_name": name, "file_size": "100",
                          "md5sum": MD5, "case_in_inventory": "yes",
                          "primary_tumour_sample_ids": "" if index == 3 else case + "-01A",
                          "normal_sample_ids": case + "-10A"})
            files.append({"file_id": file_id, "file_name": name, "file_size": 100,
                          "md5sum": MD5, "access": "open", "data_format": "MAF",
                          "experimental_strategy": "WXS",
                          "cases": [{"submitter_id": case,
                                     "project": {"project_id": "TCGA-COAD"}}]})
    write_csv(cohort / "patients.csv", list(patients[0]), patients)
    write_csv(cohort / "maf_file_links.csv", list(links[0]), links)
    (discovery / "file_inventory.json").write_text(json.dumps(files), encoding="utf-8")
    return cohort, discovery, patients, links, files


class CohortSelectionTests(unittest.TestCase):
    def test_selects_single_mafs_and_keeps_other_cases_auditable(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            cohort, _, _, _, _ = fixture(root)
            result = build_selection(cohort)
            self.assertEqual(len(result.selected_mafs), 2)
            self.assertEqual(len(result.cohort_decisions), 4)
            self.assertEqual([r["decision"] for r in result.cohort_decisions],
                             ["selected_single_maf", "pending_multiple_mafs",
                              "no_matching_maf", "selected_single_maf"])
            flagged = [r for r in result.selected_mafs if r["tumour_barcode_check_required"] == "yes"]
            self.assertEqual([r["case_submitter_id"] for r in flagged], ["TCGA-AA-0004"])
            summary = selection_summary(result, cohort)
            self.assertEqual(summary["decision_counts"]["pending_multiple_mafs"], 1)
            output = write_selection(result, cohort, root / "out")
            with (output / "selected_mafs.csv").open(newline="", encoding="utf-8") as handle:
                self.assertEqual(len(list(csv.DictReader(handle))), 2)
            self.assertTrue((output / "cohort_decisions.csv").exists())
            self.assertTrue((output / "selection_summary.json").exists())

    def test_contradictory_metadata_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            cohort, discovery, _, links, files = fixture(Path(temp))
            files[0]["md5sum"] = "b" * 32
            (discovery / "file_inventory.json").write_text(json.dumps(files), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "MD5 differs"):
                build_selection(cohort)
            files[0]["md5sum"] = MD5
            (discovery / "file_inventory.json").write_text(json.dumps(files), encoding="utf-8")
            links.append(links[0].copy())
            write_csv(cohort / "maf_file_links.csv", list(links[0]), links)
            with self.assertRaisesRegex(ValueError, "multiple cohort links"):
                build_selection(cohort)

    def test_config_section_is_required(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "phase1.json"
            path.write_text("{}", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "cohort_selection"):
                load_selection_config(path)


if __name__ == "__main__":
    unittest.main()
