"""Offline checks for matrix staging, identity mapping, and reconciliation."""

import csv
import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from src import signatures


HEADER = ["Hugo_Symbol", "Entrez_Gene_Id", "Center", "NCBI_Build", "Chromosome",
          "Start_Position", "End_Position", "Strand", "Variant_Classification",
          "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele1",
          "Tumor_Seq_Allele2", "dbSNP_RS", "dbSNP_Val_Status", "Tumor_Sample_Barcode"]


class SignatureTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.raw = self.root / "raw"
        self.raw.mkdir()
        self.output = self.root / "matrices"
        self.qc = self.root / "qc"
        self.qc.mkdir()

    def tearDown(self):
        self.temp.cleanup()

    def make_file(self, patient, file_id, snp="C", alt="A", normal_indel=True):
        barcode = patient + "-01A-01D-1234-10"
        def maf_row(position, ref, mutated, kind):
            values = {"NCBI_Build": "GRCh38", "Chromosome": "1", "Start_Position": str(position),
                      "End_Position": str(position), "Reference_Allele": ref,
                      "Tumor_Seq_Allele2": mutated, "Tumor_Sample_Barcode": barcode,
                      "Variant_Type": kind}
            return [values.get(column, "") for column in HEADER]
        rows = [maf_row(10, snp, alt, "SNP")]
        if normal_indel:
            rows.append(maf_row(20, "-", "A", "INS"))
        folder = self.raw / file_id
        folder.mkdir()
        name = file_id + ".maf.gz"
        path = folder / name
        with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(HEADER)
            writer.writerows(rows)
        body = path.read_bytes()
        file = {"file_id": file_id, "file_name": name, "case_submitter_id": patient,
                "project_id": "TCGA-COAD", "file_size": len(body),
                "md5sum": hashlib.md5(body).hexdigest(), "raw_path": path,
                "observed_tumour_barcodes": [barcode], "variant_rows": len(rows),
                "variant_type_counts": {"SNP": 1, **({"INS": 1} if normal_indel else {})}}
        return file

    def fake_generator(self, project, genome, input_dir, **options):
        self.assertEqual(genome, "GRCh38")
        self.assertFalse(options["exome"])
        staged = sorted(Path(input_dir).glob("*.maf"))
        self.assertEqual(len(staged), 2)
        barcodes = []
        for path in staged:
            with path.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            barcodes.append(rows[0]["Tumor_Sample_Barcode"])
        output = Path(options["output_directory"]) / "output"
        for kind, number in (("SBS96", 96), ("ID83", 83)):
            target = output / ("SBS" if kind == "SBS96" else "ID")
            target.mkdir(parents=True)
            with (target / f"{project}.{kind}.all").open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["MutationType", *barcodes])
                for i in range(number):
                    writer.writerow([f"context_{i}", *(1 if i == 0 else 0 for _ in barcodes)])

    def test_six_classes_and_invalid_alleles(self):
        self.assertEqual(signatures.six_class("G", "T"), "C>A")
        self.assertEqual(signatures.six_class("A", "G"), "T>C")
        with self.assertRaises(ValueError):
            signatures.six_class("A", "A")

    def test_saved_cohort_selection_and_preview_are_read_only(self):
        config = signatures.load_config()
        manifest, included, excluded = signatures.select_files(config)
        self.assertEqual(len(included), 550)
        self.assertEqual({r["case_submitter_id"] for r in excluded},
                         {"TCGA-AG-A025", "TCGA-EF-5831"})
        config_file = self.root / "config.yaml"
        config_file.write_text("matrix_generation:\n  qc_run: " + str(config["qc_run"]).replace("\\", "/") +
                               "\n  output_root: " + str(self.output).replace("\\", "/") +
                               "\n  reference_genome: GRCh38\n", encoding="utf-8")
        from io import StringIO
        from contextlib import redirect_stdout
        text = StringIO()
        with redirect_stdout(text):
            signatures.main(["--config", str(config_file), "--print-selection-only"])
        self.assertEqual(json.loads(text.getvalue())["included"], 550)
        self.assertFalse(self.output.exists())

    def test_stage_recounts_snp_and_indel_and_preserves_barcode(self):
        file = self.make_file("TCGA-AA-0001", "11111111-1111-1111-1111-111111111111")
        record = signatures.stage_maf(file, self.root)
        self.assertEqual((record["input_snp"], record["input_ins"], record["input_del"]), (1, 1, 0))
        self.assertEqual(json.loads(record["six_class_counts"]), {"C>A": 1})
        self.assertEqual(record["tumour_barcode"], file["observed_tumour_barcodes"][0])

    def test_changed_download_is_rejected(self):
        file = self.make_file("TCGA-AA-0001", "11111111-1111-1111-1111-111111111111")
        file["raw_path"].write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "changed MAF"):
            signatures.verify_inputs([file])
        self.assertFalse(self.output.exists())

    def test_duplicate_or_wrong_patient_barcodes_are_rejected(self):
        one = self.make_file("TCGA-AA-0001", "11111111-1111-1111-1111-111111111111")
        two = self.make_file("TCGA-AA-0002", "22222222-2222-2222-2222-222222222222")
        two["observed_tumour_barcodes"] = one["observed_tumour_barcodes"]
        with self.assertRaisesRegex(ValueError, "patient-matching"):
            signatures.verify_inputs([one, two])

    def test_fake_generator_outputs_patient_matrices_and_counts(self):
        files = [self.make_file("TCGA-AA-0001", "11111111-1111-1111-1111-111111111111"),
                 self.make_file("TCGA-AA-0002", "22222222-2222-2222-2222-222222222222", "G", "T")]
        config = {"qc_run": self.qc, "output_root": self.output}
        with (self.qc / "issues.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["file_id", "code"])
            writer.writerow(["33333333-3333-3333-3333-333333333333", "tumour_link_review_required"])
        excluded = [{"project_id": "TCGA-READ", "case_submitter_id": "TCGA-EF-5831",
                     "file_id": "33333333-3333-3333-3333-333333333333", "qc_status": "warning"}]
        manifest = {"selection_run": "selection", "raw_run": str(self.raw)}
        result = signatures.run_matrices(config, manifest, files, excluded,
                                         generator=self.fake_generator, package_version="fake-1")
        with (result / "SBS96.tsv").open(encoding="utf-8") as handle:
            header = next(csv.reader(handle, delimiter="\t"))
        self.assertEqual(header, ["MutationType", "TCGA-AA-0001", "TCGA-AA-0002"])
        self.assertEqual(len(signatures.read_csv(result / "count_reconciliation.csv")), 2)
        decisions = signatures.read_csv(result / "matrix_decisions.csv")
        self.assertEqual([r["decision"] for r in decisions], ["included", "included", "excluded"])
        self.assertEqual(decisions[-1]["issue_codes"], "tumour_link_review_required")
        self.assertEqual(json.loads((result / "run_manifest.json").read_text())["status"], "complete")
        self.assertFalse((result / "RUN_INCOMPLETE.txt").exists())

    def test_matrix_rejects_duplicate_samples(self):
        path = self.root / "bad.all"
        path.write_text("MutationType\tA\tA\nx\t1\t1\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            signatures.read_matrix(path, 1)

    def test_id_matrix_fills_missing_patient_with_zero(self):
        staged = [{"tumour_barcode": "TCGA-AA-0001-01A", "patient_id": "TCGA-AA-0001"},
                  {"tumour_barcode": "TCGA-AA-0002-01A", "patient_id": "TCGA-AA-0002"}]
        counts = signatures.patient_matrix(["indel_context"],
                                            {"TCGA-AA-0001-01A": {"indel_context": 2}},
                                            staged, self.root / "id.tsv", allow_zero_indel_samples=True)
        self.assertEqual(counts, {"TCGA-AA-0001": 2, "TCGA-AA-0002": 0})
        with (self.root / "id.tsv").open(encoding="utf-8") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        self.assertEqual(rows[1], ["indel_context", "2", "0"])

    def test_unclassified_counts_are_visible_and_run_needs_review(self):
        files = [self.make_file("TCGA-AA-0001", "11111111-1111-1111-1111-111111111111"),
                 self.make_file("TCGA-AA-0002", "22222222-2222-2222-2222-222222222222")]
        (self.qc / "issues.csv").write_text("file_id,code\n", encoding="utf-8")
        def generator(*args, **kwargs):
            self.fake_generator(*args, **kwargs)
            sbs = Path(kwargs["output_directory"]) / "output" / "SBS" / "crc_phase1.SBS96.all"
            with sbs.open(newline="", encoding="utf-8") as handle:
                rows = list(csv.reader(handle, delimiter="\t"))
            rows[1][1] = "0"
            with sbs.open("w", newline="", encoding="utf-8") as handle:
                csv.writer(handle, delimiter="\t").writerows(rows)
        output = signatures.run_matrices({"qc_run": self.qc, "output_root": self.output},
                                         {"selection_run": "selection", "raw_run": str(self.raw)},
                                         files, [], generator=generator, package_version="fake-1")
        manifest = json.loads((output / "run_manifest.json").read_text())
        self.assertEqual((manifest["status"], manifest["unclassified_snp"]), ("needs_review", 1))
        self.assertEqual(signatures.read_csv(output / "matrix_issues.csv")[0]["category"], "SNP")


if __name__ == "__main__":
    unittest.main()
