"""Regression tests for supplementary-filename count evidence (no network)."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import fetch_geo_data as geo


def metadata(series_files=(), descriptions=(), sample_files=()):
    lines = ['^SERIES = GSE352606']
    lines.extend(f'!Series_supplementary_file = https://ftp.ncbi.nlm.nih.gov/{name}'
                 for name in series_files)
    lines.append('^SAMPLE = GSM10159031')
    lines.extend(f'!Sample_data_processing = Supplementary files format and content: {description}'
                 for description in descriptions)
    lines.extend(f'!Sample_supplementary_file = https://ftp.ncbi.nlm.nih.gov/{name}'
                 for name in sample_files)
    return '\n'.join(lines)


class CountEvidenceTests(unittest.TestCase):
    def screen(self, **kwargs):
        return geo.classify_counts('GSE352606', metadata=metadata(**kwargs))

    def test_series_count_matrix_preferred_to_gsm_description(self):
        name = 'GSE352606_HCT116_gene_count_matrix.txt.gz'
        result = self.screen(series_files=[name], descriptions=[
            'Tab-delimited text file of raw gene-level read counts (rows = genes, columns = the four samples).'])
        self.assertEqual(result['count_status'], 'raw_counts_reported')
        self.assertEqual(result['count_evidence'], name)

    def test_geo_prefixed_rawdata_file_with_parenthetical_raw_count_description(self):
        name = 'GSE349730_Combined_4PDO_rawdata.csv.gz'
        result = self.screen(series_files=['unrelated_counts.tsv.gz', name], descriptions=[
            'Combined_4PDO_rawdata.csv: comma-separated matrix of raw (unnormalized) gene-level read counts from featureCounts.'])
        self.assertEqual(result['count_status'], 'raw_counts_reported')
        self.assertEqual(result['count_evidence'], name)

    def test_rawdata_filename_without_count_description_requires_review(self):
        result = self.screen(series_files=['GSE349730_Combined_4PDO_rawdata.csv.gz'])
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertEqual(result['count_evidence'], 'GSE349730_Combined_4PDO_rawdata.csv.gz')

    def test_prefixed_and_compressed_alias_can_identify_generic_table(self):
        name = 'GSE352606_expression.tsv.gz'
        result = self.screen(series_files=['unrelated_counts.tsv.gz', name],
                             descriptions=['expression.tsv contains raw gene-level read counts.'])
        self.assertEqual(result['count_evidence'], name)

    def test_generic_archive_is_not_proof_of_raw_counts(self):
        result = self.screen(series_files=['GSE352606_RAW.tar'])
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertEqual(result['count_evidence'], 'GSE352606_RAW.tar')

    def test_raw_note_with_archive_and_sample_files(self):
        result = self.screen(series_files=['GSE352606_RAW.tar'],
                             sample_files=['GSM10159031_counts.tsv.gz'],
                             descriptions=['Raw read counts for each sample.'])
        self.assertEqual(result['count_status'], 'raw_counts_reported')
        self.assertEqual(result['count_evidence'], 'GSM10159031_counts.tsv.gz')

    def test_reported_raw_and_normalized_use_distinct_files(self):
        result = self.screen(series_files=['counts.tsv.gz', 'expression_FPKM.tsv.gz'],
                             descriptions=['Raw read counts.', 'FPKM values.'])
        self.assertEqual(result['count_status'], 'raw_and_normalized_indicated')
        self.assertEqual(result['count_evidence'], 'counts.tsv.gz | expression_FPKM.tsv.gz')

    def test_normalized_note_does_not_hide_filename(self):
        result = self.screen(series_files=['gene_TPM.tsv.gz'], descriptions=['TPM values.'])
        self.assertEqual(result['count_status'], 'normalized_file_indicated')
        self.assertEqual(result['count_evidence'], 'gene_TPM.tsv.gz')

    def test_named_file_without_count_keyword(self):
        result = self.screen(series_files=['expression.tsv.gz'],
                             descriptions=['expression.tsv.gz contains raw read counts.'])
        self.assertEqual(result['count_evidence'], 'expression.tsv.gz')

    def test_keep_description_when_no_matching_filename(self):
        result = self.screen(series_files=['unknown.tsv.gz'], descriptions=['Raw read counts.'])
        self.assertEqual(result['count_status'], 'raw_counts_reported')
        self.assertEqual(result['count_evidence'], 'GSM10159031: Raw read counts.')

    def test_ambiguous_description_keeps_review_status(self):
        result = self.screen(series_files=['counts.tsv.gz', 'FPKM.tsv.gz'],
                             descriptions=['Raw read counts and FPKM values.'])
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertEqual(result['count_evidence'], 'counts.tsv.gz | FPKM.tsv.gz')

    def test_refresh_retries_gsm_evidence_without_overwriting_on_failure(self):
        fields = ['gse', *geo.COUNT_FIELDS]
        old = {'gse': 'GSE352606', 'count_status': 'raw_counts_reported', 'count_terms': 'RAW',
               'count_evidence': 'GSM10159031: Raw read counts.'}
        unchanged = dict(old, gse='GSE352702', count_evidence='GSE352702_RAW.tar')
        updated = dict(old, count_evidence='GSE352606_HCT116_gene_count_matrix.txt.gz')
        with TemporaryDirectory() as root:
            path = Path(root) / 'catalog.csv'
            with path.open('w', encoding='utf-8', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                writer.writerows([old, unchanged])
            with patch.object(geo, 'classify_counts', side_effect=OSError('unavailable')) as classify:
                self.assertEqual(geo.classify_csv(path, refresh_evidence=True), 1)
                self.assertEqual(classify.call_count, 1)
            with path.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual(list(csv.DictReader(stream)), [old, unchanged])
            with patch.object(geo, 'classify_counts', return_value={k: updated[k] for k in geo.COUNT_FIELDS}):
                self.assertEqual(geo.classify_csv(path, refresh_evidence=True), 0)
            with path.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual(list(csv.DictReader(stream)), [updated, unchanged])

    def test_refresh_retries_previous_no_count_file_found(self):
        fields = ['gse', *geo.COUNT_FIELDS]
        old = {'gse': 'GSE349730', 'count_status': 'no_count_file_found', 'count_terms': 'RAW',
               'count_evidence': ''}
        updated = dict(old, count_status='raw_counts_reported',
                       count_evidence='GSE349730_Combined_4PDO_rawdata.csv.gz')
        with TemporaryDirectory() as root:
            path = Path(root) / 'catalog.csv'
            with path.open('w', encoding='utf-8', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                writer.writerow(old)
            with patch.object(geo, 'classify_counts', return_value={k: updated[k] for k in geo.COUNT_FIELDS}) as classify:
                self.assertEqual(geo.classify_csv(path, refresh_evidence=True), 0)
                self.assertEqual(classify.call_count, 1)
            with path.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual(list(csv.DictReader(stream)), [updated])


if __name__ == '__main__':
    unittest.main()
