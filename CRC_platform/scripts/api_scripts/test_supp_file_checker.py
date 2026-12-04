"""Tests for the GEO raw count availability checker."""

import csv
from gzip import compress
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZIP_DEFLATED, ZipFile

import supp_file_checker as check


ACCESSION = "GSE12345"
RAW_LINK = (
    "/geo/download/?type=rnaseq_counts&acc=GSE12345&format=file"
    "&file=GSE12345_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)


def series_matrix(*, metadata="", values='"1234"\t"12"\n',
                  assay="Expression profiling by high throughput sequencing"):
    return BytesIO((
        f'!Series_geo_accession\t"{ACCESSION}"\n'
        f'!Series_type\t"{assay}"\n'
        f"{metadata}!series_matrix_table_begin\n"
        f'"ID_REF"\t"GSM1"\n{values}!series_matrix_table_end\n'
    ).encode("utf-8"))


def ranged_download(data, ranges):
    def download(_url, _pace, *, byte_range=None):
        if byte_range is None:
            response = BytesIO(data)
            response.headers = {"Content-Length": str(len(data))}
        else:
            start, end = byte_range
            ranges.append(byte_range)
            response = BytesIO(data[start:end + 1])
            response.headers = {"Content-Range": f"bytes {start}-{end}/{len(data)}"}
            response.getcode = lambda: 206
        return response

    return download


class AvailabilityTests(unittest.TestCase):
    def test_count_checker_only_probes_confirmed_bulk_studies(self):
        with TemporaryDirectory() as directory:
            catalog = Path(directory) / "studies.csv"
            output = Path(directory) / "counts.csv"
            catalog.write_text(
                "gse,seq_type\nGSE348495,spatial_transcriptomics\nGSE1001,single_cell_rna_seq\n"
                "GSE1002,multiomics\nGSE1003,rna_seq_bulk; ribo_seq\nGSE326394,CAGE\n"
                "GSE1004,bulk_rna_seq(nCounter)\nGSE1005,microarray\nGSE1006,\n"
                "GSE1008,rna_seq_bulk\nGSE1009,bulk_rna_seq\nGSE1010,ssrna_seq\n"
                "GSE336416,rna_seq_bulk\nGSE219877,bru_seq\n",
                encoding="utf-8",
            )
            def checked_row(gse, _pace):
                absent = (False, "", "", "not_available", "")
                return dict(zip(check.OUTPUT_FIELDS, (gse, *absent, *absent)))

            with (
                patch.object(check.geo, "STUDY_CATALOG", catalog),
                patch.object(check, "check_rna_seq", side_effect=checked_row) as scan,
            ):
                self.assertEqual(check.main(
                    ["GSE1007", "--input", str(catalog), "--workers", "3", "--output", str(output)]
                ), 0)
            queried = {"GSE1008", "GSE1009", "GSE1010", "GSE219877"}
            self.assertEqual({call.args[0] for call in scan.call_args_list}, queried)
            with output.open(encoding="utf-8-sig", newline="") as stream:
                rows = {row["gse"]: row for row in csv.DictReader(stream)}
            self.assertEqual(
                {gse for gse, row in rows.items() if row["status"] == "skipped"},
                {"GSE348495", "GSE1001", "GSE1002", "GSE1003", "GSE326394", "GSE1004",
                 "GSE1005", "GSE1006", "GSE1007", "GSE336416"},
            )
            self.assertEqual({gse for gse, row in rows.items() if row["status"] == "not_available"}, queried)
            self.assertEqual(rows["GSE348495"]["has_rna_seq_counts"], "False")
            self.assertIn("Excluded from bulk RNA-seq count review (CosMx SMI)", rows["GSE348495"]["detail"])
            self.assertIn("HyperTRIBE", rows["GSE336416"]["detail"])

    def test_skip_series_matrix_still_checks_other_sources(self):
        absent = check.Check(False, "No generated file")
        supplementary = check.CountChecks(check.Check(True, "Streamed counts", "https://example.test/counts"), absent)
        with (
            patch.object(check, "submitter_counts") as series,
            patch.object(check, "ncbi_counts", return_value=absent) as ncbi,
            patch.object(check, "supplementary_counts", return_value=supplementary) as supplements,
        ):
            row = check.check_rna_seq(ACCESSION, lambda: None, skip_series_matrix=True)
        self.assertEqual(row["source"], "submitter_supplementary")
        series.assert_not_called()
        ncbi.assert_called_once()
        supplements.assert_called_once()

    def test_rsem_and_integer_availability_use_independent_binary_results(self):
        missing = check.Check(None, "The download could not be previewed")
        verified = check.Check(True, "Verified RSEM file", "https://example.test/rsem.tsv")
        for rsem, expected in ((missing, False), (verified, True)):
            with (
                self.subTest(rsem=rsem),
                patch.object(check, "ncbi_counts", return_value=missing),
                patch.object(check, "supplementary_counts", return_value=check.CountChecks(missing, rsem)),
            ):
                row = check.check_rna_seq(ACCESSION, lambda: None, skip_series_matrix=True)
            self.assertIs(row["has_rna_seq_counts"], False)
            self.assertIs(row["has_rsem_expected_counts"], expected)
            self.assertEqual(row["rsem_status"], "available" if expected else "not_available")
            self.assertIn(rsem.detail, row["rsem_detail"])

    def test_mixed_space_header_and_tab_data(self):
        table = BytesIO(b"Geneid    S1    S2\nENSG1\t4\t8\nENSG2\t0\t12\n")
        result = check.inspect_supplementary_table(table)
        self.assertIs(result.available, True)
        self.assertIn("2 columns (S1 | S2)", result.detail)

    def test_star_count_matrix_with_unheaded_row_numbers(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_processedCounts.txt"
        series = (f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
                  f"!Series_sample_id = GSM1\n!Series_supplementary_file = {url}\n")
        sample = ("^SAMPLE = GSM1\n!Sample_title = Sample one\n!Sample_library_strategy = RNA-Seq\n"
                  "!Sample_data_processing = Reads were count using STAR2.4.2a with default parameters.\n"
                  "!Sample_data_processing = Counts were normalized and tested using DESeq2.\n"
                  "!Sample_data_processing = Supplementary files format and content: Tab separated count matrices\n")
        data = b'"GENE_ID"\t"S1"\t"S2"\n"5"\t"ENSG00000233750"\t1\t2\n"6"\t"ENSG00000268903"\t3\t0\n'
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value=sample),
            patch.object(check, "open_download", return_value=BytesIO(data)),
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None).raw
        self.assertIs(result.available, True)
        self.assertIn("2 columns (S1 | S2)", result.detail)

    def test_per_sample_count_layouts(self):
        tables = (
            b"ENSG00000000003.1\t7\nENSG00000000005.2\t0\n",
            b"NM_000014\t0\nNM_000015.2\t18\n",
            b"ENSG00000223972\t1;1\t11869;12010\t12227;12057\t+;+\t1735\t0\n"
            b"ENSG00000227232\t1\t14404\t29554\t-\t1351\t31\n",
            b"#Gene\tGene\tBiotype\tGSM1\nENSG00000282222\tAC073488.4\tpseudogene\t0.0\n"
            b"ENSG00000282221\tAC119427.1\tantisense\t5.0\n",
            b"N_unmapped\t3\t3\t3\nN_multimapping\t2\t2\t2\nN_noFeature\t1\t1\t1\n"
            b"N_ambiguous\t0\t0\t0\nENSG00000000003.1\t6\t3\t3\n",
        )
        for table in tables:
            with self.subTest(header=table.splitlines()[0]):
                result = check.inspect_supplementary_table(BytesIO(table))
                self.assertIs(result.available, True)

    def test_streams_file_with_conflicting_normalized_metadata(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_raw_counts.tsv"
        series = (f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
                  f"!Series_sample_id = GSM1\n!Series_supplementary_file = {url}\n")
        sample = ("^SAMPLE = GSM1\n!Sample_title = Sample\n!Sample_library_strategy = RNA-Seq\n"
                  "!Sample_data_processing = Supplementary files format and content: "
                  "TSV file containing DESeq2 normalized counts for each sample.\n")
        for header, expected in (("S1", False), ("S1 raw_count", True)):
            with (
                self.subTest(header=header),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(
                    f"gene_id\t{header}\nENSG1\t17\n".encode())) as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
                self.assertIs(result.available, expected)
                request.assert_called_once()
                self.assertIn("Streamed 1 feature rows", result.detail)

    def test_strand_specific_rna_seq_with_annotation_columns(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_counts.tsv"
        series = (f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
                  f"!Series_sample_id = GSM1\n!Series_supplementary_file = {url}\n")
        sample = ("^SAMPLE = GSM1\n!Sample_title = Sample one\n!Sample_library_strategy = ssRNA-seq\n"
                  "!Sample_data_processing = counts.tsv contains raw read counts.\n")
        for value, expected in (("17", True), ("17.25", None)):
            with (
                self.subTest(value=value),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(
                    f"lncRNA_id\tGSM1\texternal_gene_name\nENST1\t{value}\tGene1\n".encode())),
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
                self.assertIs(result.available, expected)
                self.assertIn("GSM1", result.detail)

    def test_geo_metadata_accepts_gzip_compression(self):
        text = f"^SERIES = {ACCESSION}\n"
        response = BytesIO(compress(text.encode()))
        response.headers = {"Content-Encoding": "gzip"}
        with patch.object(check.geo, "open_geo_metadata", return_value=response) as request:
            self.assertEqual(check.geo.request_geo_text(ACCESSION, "self", 25), text)
        self.assertEqual(request.call_args.args[0].get_header("Accept-encoding"), "gzip")

    def test_submitter_verifies_raw_units_and_integer_values(self):
        raw = '!Sample_data_processing\t"The VALUE column contains raw gene counts."\n'
        self.assertIs(check.inspect_series_matrix(series_matrix(metadata=raw), ACCESSION).available, True)
        fractional = series_matrix(metadata=raw, values='"1234"\t"0.25"\n')
        self.assertIsNone(check.inspect_series_matrix(fractional, ACCESSION).available)

    def test_series_matrix_link_alone_does_not_prove_counts(self):
        raw_suppl = (
            '!Sample_data_processing\t"Supplementary_files_format_and_content: '
            'matrix values are raw counts."\n'
        )
        cases = (
            (series_matrix(values=""), False),
            (series_matrix(assay="Expression profiling by array"), False),
            (series_matrix(metadata='!Sample_value_type\t"TPM normalized expression values"\n'), False),
            (series_matrix(metadata=raw_suppl), None),
            (series_matrix(), None),
        )
        for stream, expected in cases:
            with self.subTest(expected=expected, data=stream.getvalue()):
                self.assertIs(check.inspect_series_matrix(stream, ACCESSION).available, expected)

    def test_series_matrix_recognizes_documented_rsem_estimates(self):
        stream = series_matrix(metadata='!Sample_value_type\t"RSEM expected counts"\n', values='"1234"\t"12.5"\n')
        result = check.inspect_series_matrix(stream, ACCESSION)
        self.assertIs(result.available, True)
        self.assertEqual(result.kind, "rsem")

    def test_series_matrix_checks_documented_normalized_values(self):
        stream = series_matrix(metadata='!Sample_value_type\t"logCPM normalized expression"\n',
                               values='"1234"\t"-0.25"\n')
        result = check.inspect_series_matrix(stream, ACCESSION, include_normalized=True)
        self.assertIs(result.available, True)
        self.assertEqual(result.kind, "normalized")

    def test_ncbi_fallback_accepts_only_a_downloadable_raw_counts_link(self):
        normalized = RAW_LINK.replace("_raw_counts_", "_norm_counts_TPM_")
        other_series = RAW_LINK.replace(ACCESSION, "GSE99999")
        page = (
            f"<title>Download data for {ACCESSION} - GEO - NCBI</title>"
            f'<a href="{normalized}">normalized counts</a>'
            f'<a href="{other_series}">another study</a>'
            f'<a href="{RAW_LINK.replace("&", "&amp;")}">raw counts</a>'
        ).encode()
        with patch.object(check, "open_download", side_effect=[BytesIO(page), BytesIO(b"\x1f\x8b")]) as request:
            result = check.ncbi_counts(ACCESSION, lambda: None)
        self.assertIs(result.available, True)
        self.assertEqual(result.url, "https://www.ncbi.nlm.nih.gov" + RAW_LINK)
        self.assertEqual(request.call_count, 2)
        self.assertTrue(request.call_args.kwargs["probe"])

    def test_ncbi_distinguishes_absence_from_an_unexpected_page(self):
        for page, expected in (
            (f"<title>Download data for {ACCESSION} - GEO - NCBI</title>", False),
            ("<title>Checking your browser</title>", None),
        ):
            with self.subTest(page=page), patch.object(check, "open_download", return_value=BytesIO(page.encode())):
                self.assertIs(check.ncbi_counts(ACCESSION, lambda: None).available, expected)

    def test_ncbi_uses_one_listing_for_raw_and_normalized_files(self):
        normalized = RAW_LINK.replace("_raw_counts_", "_norm_counts_TPM_")
        links = [RAW_LINK, normalized]
        page = f"<title>Download data for {ACCESSION} - GEO - NCBI</title>" + "".join(
            f'<a href="{url.replace("&", "&amp;")}">matrix</a>' for url in links)
        with patch.object(check, "open_download", side_effect=[
            BytesIO(page.encode()), BytesIO(b"\x1f\x8b"), BytesIO(b"\x1f\x8b"),
        ]) as request:
            results = check.ncbi_matrix_checks(ACCESSION, lambda: None, need_normalized=True)
        self.assertIs(results["raw"].available, True)
        self.assertIs(results["normalized"].available, True)
        self.assertEqual(results["normalized"].url, "https://www.ncbi.nlm.nih.gov" + normalized)
        self.assertEqual(request.call_count, 3)

    def test_series_supplement_with_gene_annotations_verifies_raw_sample_counts(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/{ACCESSION}_gene_count_matrix.txt.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {url}\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_library_strategy = RNA-Seq\n"
            "!Sample_data_processing = Supplementary file: tab-delimited output from featureCounts.\n"
        )
        for value, expected in (("17", True), ("0.25", None)):
            table = ("gene_id\tcontrol\ttreated\tgene_name\tgene_chr\ttf_family\n"
                     f"ENSG1\t12\t{value}\tGENE1\tchr1\tHomeobox\n")
            with (
                self.subTest(value=value),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(compress(table.encode()))),
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
            self.assertIs(result.available, expected)
            if expected is True:
                self.assertEqual(result.url, url)

    def test_excel_workbook_with_generic_name_is_streamed(self):
        from openpyxl import Workbook

        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/{ACCESSION}_processed_data.xlsx"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_supplementary_file = {url}\n"
        )
        workbook = Workbook()
        workbook.active.append(("Study notes",))
        counts = workbook.create_sheet("gene_counts")
        counts.append(("gene_id", "sample1_count", "sample1_FPKM"))
        counts.append(("ENSG1", 17, 0.64))
        data = BytesIO()
        workbook.save(data)
        workbook.close()
        ranges = []
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check, "open_download", side_effect=ranged_download(data.getvalue(), ranges)),
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None).raw
        self.assertIs(result.available, True)
        self.assertIn("Excel worksheet 'gene_counts'", result.detail)
        self.assertIn("1 column (sample1_count)", result.detail)
        self.assertTrue(ranges)

    def test_supplement_does_not_infer_raw_units_from_integer_values(self):
        self.assertIsNone(check.supplementary_units("gene_count_matrix.txt.gz", []))
        self.assertIs(check.supplementary_units("gene_counts_TPM.tsv.gz", []), False)
        self.assertIsNone(check.supplementary_units("raw_counts.tsv.gz", ["The values are normalized."]))
        self.assertIs(check.supplementary_units(
            "gene_counts.tsv.gz", ["The file contains unnormalized integer featureCounts read counts."]), True)

    def test_supplement_previews_semicolon_separated_counts(self):
        table = BytesIO(b"Ensembl_ID;SW480_1;SW480_2;SW620_1;SW620_2\nENSG1;297;333;182;141\n")
        self.assertIs(check.inspect_supplementary_table(table).available, True)

    def test_supplement_previews_ensid_gene_column(self):
        table = BytesIO(b"ENSID\tS1\tS2\nENSG00000000003.15\t0\t38\nENSG00000000005.6\t14\t8\n")
        self.assertIs(check.inspect_supplementary_table(table).available, True)

    def test_accid_header_and_feature_annotations(self):
        table = BytesIO(b"AccID\tHCT8-CON-1\tHCT8-OE-1\tExonLength\tGeneAnno\tLocation(GRCh38.p13)\n"
                        b"ENSG1\t2485\t1817\t3768\ttetraspanin 6\tchrX:10-20\n")
        result = check.inspect_supplementary_table(table)
        self.assertIs(result.available, True)
        self.assertIn("2 columns (HCT8-CON-1 | HCT8-OE-1)", result.detail)

    def test_worksheet_titles_provide_raw_count_evidence(self):
        from openpyxl import Workbook

        cases = (
            ("Alice_Azenta_HTseq_raw_reads", 17, {"require_count_columns": True}, True),
            ("Raw_counts", 17, {"require_count_columns": True}, True),
            ("Raw_counts", 2.5, {"require_count_columns": True}, None),
            ("Raw_counts_TPM", 17, {"require_count_columns": True}, None),
            ("Raw_counts", 17, {"require_raw_column": True}, None),
            ("TPM", 17, {}, False),
            ("Expression", 17, {"require_count_columns": True}, None),
        )
        for title, value, options, expected in cases:
            with self.subTest(title=title, value=value, options=options):
                workbook = Workbook()
                worksheet = workbook.active
                worksheet.title = title
                worksheet.append(("Gene_ID", "LoVo-P1", "LoVo-L1"))
                worksheet.append(("ENSG1", value, 12))
                data = BytesIO()
                workbook.save(data)
                workbook.close()
                data.seek(0)
                result = check.inspect_workbook_counts(data, **options)
                self.assertIs(result.available, expected)
                if expected:
                    self.assertIn(f"Excel worksheet {title!r}", result.detail)

    def test_two_header_numreads_table_is_estimated(self):
        table = BytesIO(b"Sample\tWT_1\tWT_2\nName\tNumReads\tNumReads\nENSG1\t5.096\t1.244\n")
        result = check.inspect_supplementary_table(table)
        self.assertIs(result.available, False)
        self.assertIn("NumReads", result.detail)

    def test_count_sheet_is_distinct_from_tpm_sheet(self):
        try:
            from openpyxl import Workbook
        except ImportError:
            self.skipTest("openpyxl is unavailable")
        with BytesIO() as stream:
            workbook = Workbook()
            workbook.active.title = "TPM"
            workbook.active.append(["gene_id", "GSM1"])
            workbook.active.append(["ENSG1", 4.2])
            counts = workbook.create_sheet("count")
            counts.append(["gene_id", "GSM1"])
            counts.append(["ENSG1", 17])
            workbook.save(stream)
            workbook.close()
            stream.seek(0)
            result = check.inspect_workbook_counts(stream, require_count_columns=True)
            self.assertIs(result.available, True)
            self.assertIn("worksheet 'count'", result.detail)
            stream.seek(0)
            result = check.inspect_workbook_counts(stream, require_raw_column=True, documented_nonraw=True)
            self.assertIs(result.available, False)

    def test_space_delimited_counts_with_unlabeled_gene_column(self):
        table = BytesIO(b'"1-TAGCGT" "2-ACGAAT"\n"RP11-34P13.7" 0 7\n"AL627309.1" 1 0\n')
        result = check.inspect_supplementary_table(table)
        self.assertIs(result.available, True)
        self.assertIn("2 columns (1-TAGCGT | 2-ACGAAT)", result.detail)

    def test_preview_checks_labeled_raw_columns_in_a_mixed_expression_table(self):
        header = "miRNA id\tS1 fraction\tS1 count\tS1 fractional_count\n"
        for raw, available in (("27", True), ("27.1", None)):
            with self.subTest(raw=raw):
                body = f"{header}hsa-miR-21\t2.17\t{raw}\t13.4\n"
                result = check.inspect_supplementary_table(BytesIO(body.encode()))
                self.assertIs(result.available, available)
                if available:
                    self.assertIn("1 column (S1 count)", result.detail)
        self.assertIsNone(check.inspect_supplementary_table(
            BytesIO(b"miRNA id\tS1 TPM\nhsa-miR-21\t2.17\n"), require_count_columns=True).available)
        self.assertIs(check.inspect_supplementary_table(
            BytesIO(b"gene\tS1 count\tS1 FPKM\nENSG1\t27.1\t2.17\n"),
            rsem=True, require_count_columns=True).available, True)

    def test_gz_named_zip_streams_utf16_counts_using_byte_ranges(self):
        matrix = BytesIO()
        with ZipFile(matrix, "w") as archive:
            archive.writestr("raw_counts_matrix.txt", "gene_id\tCP1436_count\tCP1531_count\nENSG1\t1\t0\n".encode("utf-16"),
                             compress_type=ZIP_DEFLATED)
            archive.writestr("companion.bin", b"0" * (8 * check.ZIP_BLOCK_BYTES))
        data = matrix.getvalue()
        url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_raw_counts_matrix.txt.gz"
        ranges = []

        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_supplementary_file = {url}\n"
        )
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check, "open_download", side_effect=ranged_download(data, ranges)),
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None).raw
        self.assertIs(result.available, True)
        self.assertIn("ZIP member raw_counts_matrix.txt", result.detail)
        self.assertIn("CP1436_count | CP1531_count", result.detail)
        self.assertTrue(ranges)
        self.assertLess(sum(end - start + 1 for start, end in ranges), len(data) // 2)

    def test_unprocessed_filename_hints_select_count_previews(self):
        cases = (
            ("raw.tsv", b"gene\tGSM1\nENSG1\t17\n", True),
            ("counts.tsv", b"gene\tGSM1\nENSG1\t17\n", True),
            ("RC.gene.gz", compress(b"gene\tGSM1\nENSG1\t17\n"), True),
            ("expression_matrix.tsv", b"gene\tS1 raw_count\tS1 fraction\nENSG1\t17\t0.46\n", True),
            ("expression_matrix.tsv", b"gene\tS1\nENSG1\t17\n", None),
            ("processed_data.txt.gz", compress(b"gene\tS1_count\tS1_FPKM\nENSG1\t17\t0.46\n"), True),
            ("processed_data.txt.gz", compress(b"gene\tS1\nENSG1\t17\n"), None),
            ("counts_norm.tsv", b"gene\tGSM1\nENSG1\t17\n", False),
        )
        for name, table, expected in cases:
            url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_{name}"
            series = (
                f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
                f"!Series_supplementary_file = {url}\n"
            )
            with (
                self.subTest(name=name, expected=expected),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check, "open_download", return_value=BytesIO(table)) as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
                self.assertIs(result.available, expected)
                request.assert_called_once()

    def test_sample_processing_describes_deposited_count_units(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/{ACCESSION}_expression.tsv.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {url}\n"
        )
        cases = (
            ("Supplementary files format and content: Tab-separated output from featureCounts utility. "
             "Counts were normalized with DESeq2 for analysis.", True, "output from featureCounts"),
            ("Read count extraction was performed using htseq-count. "
             "Supplementary_files_format_and_content: tab-delimited text file with read count values.", True,
             "using htseq-count"),
            ("Aligned reads were quantified against Ensembl using featureCounts. "
             "Differential expression used TMM normalization. Supplementary files format and content: all counts",
             True, "using featureCounts"),
            ("Supplementary files format and content: all counts", None, "with integer values"),
            ("Supplementary files include estimated gene-level read counts.", None, "estimated gene-level read counts"),
            ("Samples were quantified with featureCounts. The uploaded expression matrix contains FPKM values.",
             False, "contains FPKM"),
            ("The counts were normalized and provided as a tab-delimited file.",
             False, "normalized and provided"),
            ("Read counts were normalized with DESeq2. The supplementary files contain expression data.", None,
             "with integer values"),
            ("Supplementary files contain no raw counts.", False, "contain no raw counts"),
        )
        for notes, available, evidence in cases:
            sample = f"^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_data_processing = {notes}\n"
            with (
                self.subTest(notes=notes),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(compress(b"gene\tGSM1\nENSG1\t13\n")))
                as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
                self.assertIs(result.available, available)
                self.assertIn(evidence, result.detail)
                request.assert_called_once()

    def test_processing_notes_link_to_the_correct_attachment(self):
        directory = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/"
        count_url = directory + f"{ACCESSION}_expression.tsv.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {directory}{ACCESSION}_abundance.tsv.gz\n"
            f"!Series_supplementary_file = {count_url}\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_data_processing = "
            "Supplementary files format and content: abundance.tsv contains normalized TPM values; "
            "expression.tsv contains gene-level read counts for the RNA-seq samples.\n"
        )
        table = compress(b"Gene\tGSM1\tSymbol\tChr\tGeneType\tDescription\nENSG1\t13\tGENE1\tchr1\tprotein_coding\tTest\n")
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value=sample),
            patch.object(check, "open_download", side_effect=lambda *_: BytesIO(table)) as request,
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None).raw
        self.assertIs(result.available, True)
        self.assertEqual(result.url, count_url)
        self.assertEqual([call.args[0] for call in request.call_args_list], [
            directory + f"{ACCESSION}_abundance.tsv.gz", count_url
        ])

    def test_processing_distinguishes_sparse_umi_counts_from_companion_files(self):
        directory = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSMnnn/GSM1/suppl/"
        counts_url = directory + "GSM1_matrix.mtx.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            "!Series_sample_id = GSM1\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_data_processing = "
            "Supplementary_files_format_and_content: tsv files list genes and barcodes, "
            "mtx files contain gene UMI counts.\n"
            f"!Sample_supplementary_file_1 = {directory}GSM1_genes.tsv.gz\n"
            f"!Sample_supplementary_file_2 = {counts_url}\n"
        )
        matrix = compress(b"%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 7\n")
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value=sample),
            patch.object(check, "open_download", return_value=BytesIO(matrix)) as request,
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None).raw
        self.assertIs(result.available, True)
        self.assertEqual(result.url, counts_url)
        self.assertEqual(request.call_count, 1)

    def test_series_archive_does_not_duplicate_reviewed_sample_files(self):
        bundle = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/{ACCESSION}_RAW.tar"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {bundle}\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n"
            "!Sample_data_processing = Supplementary files contain FPKM values.\n"
            "!Sample_supplementary_file = https://ftp.ncbi.nlm.nih.gov/geo/samples/GSMnnn/GSM1/suppl/GSM1_expression.tsv.gz\n"
        )
        for extra_samples, available in (("", False), ("!Series_sample_id = GSM2\n", None)):
            with (
                self.subTest(extra_samples=extra_samples),
                patch.object(check.geo, "geo_metadata", return_value=series + extra_samples),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(
                    compress(b"gene_id\tGSM1\nENSG1\t9.45\n"))) as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
                self.assertIs(result.available, available)
                self.assertIn("contain FPKM values", result.detail)
                self.assertEqual(f"{ACCESSION}_RAW.tar" in result.detail, available is None)
                request.assert_called_once()

    def test_processing_identifies_count_estimation_even_without_rsem_in_filename(self):
        directory = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/"
        counts_url = directory + f"{ACCESSION}_raw_count_matrix.txt.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {counts_url}\n"
            f"!Series_supplementary_file = {directory}{ACCESSION}_TPM.txt.gz\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n"
            "!Sample_data_processing = Gene expression quantification was performed using RSEM.\n"
            "!Sample_data_processing = Supplementary files format and content: tab-delimited raw read counts.\n"
            "!Sample_data_processing = Supplementary files format and content: tab-delimited TPM values.\n"
        )
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value=sample),
            patch.object(check, "open_download", side_effect=lambda *_: BytesIO(
                compress(b"gene\tGSM1\nENSG1\t9.45\n"))),
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None)
        self.assertIs(result.raw.available, False)
        self.assertIs(result.rsem.available, True)
        self.assertIn("using RSEM", result.rsem.detail)

    def test_processing_links_rsem_to_gene_counts_instead_of_differential_summary(self):
        directory = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/"
        counts_url = directory + f"{ACCESSION}_gene_counts.txt.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n"
            f"!Series_supplementary_file = {directory}{ACCESSION}_diff_summary.txt.gz\n"
            f"!Series_supplementary_file = {counts_url}\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n"
            "!Sample_data_processing = Using RSEM, Read Counts for each sample gene/transcript were obtained.\n"
            "!Sample_data_processing = Supplementary files format and content: "
            "Tab-delimited text file includes gene counts for each sample.\n"
            "!Sample_data_processing = Supplementary files format and content: "
            "Tab-delimited text file includes information of differential genes.\n"
        )
        table = compress(b"gene_id\tsiCtr\tsiHBO1\tGO\tKO_name\nENSG1\t22.81\t22.4\tGO:1\tAnnotation\n")
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value=sample),
            patch.object(check, "open_download", return_value=BytesIO(table)) as request,
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None)
        self.assertIs(result.raw.available, False)
        self.assertIs(result.rsem.available, True)
        self.assertEqual(result.rsem.url, counts_url)
        self.assertIn("Using RSEM", result.rsem.detail)
        request.assert_called_once_with(counts_url, unittest.mock.ANY)

    def test_study_can_have_raw_rsem_and_normalized_downloads(self):
        directory = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/"
        raw_url = directory + f"{ACCESSION}_raw_counts.tsv.gz"
        rsem_url = directory + f"{ACCESSION}_RSEM_counts.tsv.gz"
        normalized_url = directory + f"{ACCESSION}_expression.tsv.gz"
        family = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {raw_url}\n"
            f"!Series_supplementary_file = {rsem_url}\n!Series_supplementary_file = {normalized_url}\n"
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n"
            "!Sample_data_processing = Supplementary files include expression.tsv with logCPM normalized values.\n"
        )
        response = [
            BytesIO(compress(b"gene\tGSM1\nENSG1\t13\n")),
            BytesIO(b"\x1f\x8b"),
        ]
        absent = check.Check(False, "no matrix")
        series, sample = family.split("^SAMPLE", 1)
        with (
            patch.object(check, "submitter_counts", return_value=check.CountChecks.shared(False, "no matrix")),
            patch.object(check, "ncbi_matrix_checks", return_value={"raw": absent, "normalized": absent}),
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value="^SAMPLE" + sample),
            patch.object(check, "open_download", side_effect=response) as request,
        ):
            result = check.check_rna_seq(ACCESSION, lambda: None, include_normalized=True)
        self.assertEqual(result["status"], "available")
        self.assertEqual(result["rsem_status"], "available")
        self.assertEqual(result["normalized_status"], "available")
        self.assertEqual(result["normalized_download_url"], normalized_url)
        self.assertIn("logCPM normalized values", result["normalized_detail"])
        self.assertTrue(request.call_args.kwargs["probe"])

    def test_normalized_enrichment_scores_are_not_normalized_expression(self):
        family = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = "
            f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/{ACCESSION}_gseapy.gene_set.prerank.report.csv.gz\n"
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_data_processing = "
            "Supplementary files include a GSEA report with normalized enrichment scores.\n"
        )
        series, sample = family.split("^SAMPLE", 1)
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value="^SAMPLE" + sample),
            patch.object(check, "open_download") as request,
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None, need_normalized=True)
        self.assertIs(result.normalized.available, False)
        request.assert_not_called()

    def test_rsem_counts_and_companion_normalized_file_have_separate_units(self):
        directory = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/{ACCESSION}/suppl/"
        expected_url = directory + f"{ACCESSION}_rsem.tsv.gz"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {expected_url}\n"
            f"!Series_supplementary_file = {directory}{ACCESSION}_rsem_TPM.csv.gz\n"
        )
        sample = (
            "^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_library_strategy = RNA-Seq\n"
        )
        with (
            patch.object(check.geo, "geo_metadata", return_value=series),
            patch.object(check.geo, "request_geo_text", return_value=sample),
            patch.object(check, "open_download", side_effect=[
                BytesIO(compress(b"gene_id\texpected_count\nENSG1\t3.5\n")),
                BytesIO(compress(b"gene_id\tTPM\nENSG1\t2.1\n")),
            ]) as request,
        ):
            result = check.supplementary_counts(ACCESSION, lambda: None)
        self.assertIsNone(result.raw.available)
        self.assertIs(result.rsem.available, True)
        self.assertEqual(result.rsem.url, expected_url)
        self.assertIn("RSEM attachment listed by GEO", result.rsem.detail)
        self.assertEqual(request.call_count, 2)

    def test_rsem_attachment_can_also_have_a_distinct_raw_count_column(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_RSEM_counts.tsv"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            f"!Series_supplementary_file = {url}\n"
        )
        for heading, raw in (("raw_count", True), ("count", None)):
            table = f"gene_id\t{heading}\texpected_count\tTPM\nENSG1\t17\t12.46\t3.18\n".encode()
            with (
                self.subTest(heading=heading),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check, "open_download", return_value=BytesIO(table)) as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None)
                self.assertIs(result.rsem.available, True)
                self.assertIs(result.raw.available, raw)
                request.assert_called_once_with(url, unittest.mock.ANY)

    def test_standard_rsem_file_checks_the_expected_count_column(self):
        valid = BytesIO(b"gene_id\tlength\texpected_count\tTPM\tFPKM\nENSG1\t26\t2.75\t10.5\t500.75\n")
        normalized = BytesIO(b"gene_id\tTPM\tFPKM\nENSG1\t2.75\t10.5\n")
        self.assertIs(check.inspect_supplementary_table(valid, rsem=True, require_expected_column=True).available, True)
        self.assertIsNone(check.inspect_supplementary_table(
            normalized, rsem=True, require_expected_column=True).available)

    def test_sample_supplement_uses_the_sample_assay(self):
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Expression profiling by high throughput sequencing\n"
            "!Series_sample_id = GSM1\n"
        )
        url = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSMnnn/GSM1/suppl/GSM1_raw_counts.mtx.gz"
        matrix = compress(b"%%MatrixMarket matrix coordinate integer general\n% metadata\n3 2 1\n1 2 27\n")
        for strategy, expected in (("RNA-Seq", True), ("ATAC-seq", False)):
            sample = (f"^SAMPLE = GSM1\n!Sample_title = HCT116\n!Sample_library_strategy = {strategy}\n"
                      f"!Sample_supplementary_file = {url}\n")
            with (
                self.subTest(strategy=strategy),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(matrix)) as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
            self.assertIs(result.available, expected)
            self.assertEqual(request.call_count, int(expected))

    def test_generic_other_assay_allows_count_preview(self):
        url = f"https://ftp.ncbi.nlm.nih.gov/{ACCESSION}_gene_counts.tsv"
        series = (
            f"^SERIES = {ACCESSION}\n!Series_type = Other\n"
            f"!Series_sample_id = GSM1\n!Series_supplementary_file = {url}\n"
        )
        for strategy, expected in (("OTHER", True), ("RNA-Seq", True), ("ATAC-seq", None)):
            sample = f"^SAMPLE = GSM1\n!Sample_title = Sample one\n!Sample_library_strategy = {strategy}\n"
            with (
                self.subTest(strategy=strategy),
                patch.object(check.geo, "geo_metadata", return_value=series),
                patch.object(check.geo, "request_geo_text", return_value=sample),
                patch.object(check, "open_download", return_value=BytesIO(b"gene_id\tGSM1\nENSG1\t17\n")) as request,
            ):
                result = check.supplementary_counts(ACCESSION, lambda: None).raw
                self.assertIs(result.available, expected)
                self.assertEqual(request.call_count, int(expected is True))

    def test_check_uses_existing_checks_first_and_falls_back_to_supplementary_counts(self):
        series = check.CountChecks(check.Check(True, "raw", "https://example.test"), check.Check(False, "no RSEM"))
        supplementary = check.CountChecks(check.Check(False, "raw"), check.Check(True, "RSEM", "https://example.test/rsem"))
        with (
            patch.object(check, "submitter_counts", return_value=series),
            patch.object(check, "ncbi_counts") as generated,
            patch.object(check, "supplementary_counts", return_value=supplementary) as fallback,
        ):
            result = check.check_rna_seq(ACCESSION, lambda: None)
        self.assertEqual(result["source"], "submitter_series_matrix")
        self.assertIs(result["has_rsem_expected_counts"], True)
        self.assertEqual(result["rsem_source"], "submitter_supplementary")
        generated.assert_not_called()
        self.assertFalse(fallback.call_args.kwargs["need_raw"])

        after_submitter = (
            (False, True, None, True, "ncbi_generated"),
            (False, False, True, True, "submitter_supplementary"),
            (None, None, True, True, "submitter_supplementary"),
            (False, False, False, False, ""),
            (False, False, None, False, ""),
            (None, False, False, False, ""),
        )
        for submitter, generated, supplementary, expected, source in after_submitter:
            with (
                self.subTest(expects=expected),
                patch.object(check, "submitter_counts", return_value=check.CountChecks(
                    check.Check(submitter, "matrix"), check.Check(False, "no RSEM"))),
                patch.object(check, "ncbi_counts", return_value=check.Check(generated, "generated")),
                patch.object(check, "supplementary_counts", return_value=check.CountChecks(
                    check.Check(supplementary, "supplement"), check.Check(False, "no RSEM"))) as fallback,
            ):
                result = check.check_rna_seq(ACCESSION, lambda: None)
                self.assertIs(result["has_rna_seq_counts"], expected)
                self.assertEqual(result["source"], source)
            self.assertEqual(result["status"], "available" if expected else "not_available")
            if not expected and None in (submitter, generated, supplementary):
                self.assertIn("No downloadable raw counts verified", result["detail"])
            self.assertEqual(fallback.call_args.kwargs["need_raw"], generated is not True)

    def test_csv_input_generates_one_report_row_per_accession(self):
        def row(gse, _pace):
            available = gse == ACCESSION
            status = "available" if available else "not_available"
            return dict(zip(check.OUTPUT_FIELDS, (gse, available, "", "", status, "", False, "", "", "not_available", "")))

        with TemporaryDirectory() as directory:
            source = Path(directory) / "studies.csv"
            output = Path(directory) / "report.csv"
            catalog = Path(directory) / "catalog.csv"
            source.write_text(f"gse,title\n{ACCESSION},A\n{ACCESSION.lower()},B\nGSE67890,C\n", encoding="utf-8")
            catalog.write_text(f"gse,seq_type\n{ACCESSION},rna_seq_bulk\nGSE67890,bulk_rna_seq\n", encoding="utf-8")
            with (
                patch.object(check.geo, "STUDY_CATALOG", catalog),
                patch.object(check, "check_rna_seq", side_effect=row),
            ):
                self.assertEqual(check.main(["--bulk-review", "--input", str(source), "--output", str(output)]), 0)
            with output.open(encoding="utf-8-sig", newline="") as stream:
                actual = [(row["gse"], row["has_rna_seq_counts"]) for row in csv.DictReader(stream)]
            self.assertEqual(actual, [(ACCESSION, "True"), ("GSE67890", "False")])


if __name__ == "__main__":
    unittest.main()
