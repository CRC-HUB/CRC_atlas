"""Regression tests for GEO study discovery, sample exports, and count evidence (no network)."""

from contextlib import closing
import csv
from io import BytesIO
import json
from pathlib import Path
import sqlite3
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


class StudyDiscoveryTests(unittest.TestCase):
    def test_sample_cancer_labels_distinguish_other_primaries_from_crc(self):
        cases = [
            ({'title': ['Sample_001, Breast cancer, biopsy']}, 'breast cancer'),
            ({'title': ['Appendiceal adenocarcinoma biopsy']}, 'appendiceal adenocarcinoma'),
            ({'source_name_ch1': ['Squamous Cell Carcinoma of Lung']}, 'carcinoma of lung'),
            ({'characteristics_ch1': ['tissue: bone, primary tumor: Prostate adenocarcinoma']},
             'prostate adenocarcinoma'),
            ({'characteristics_ch1': ['cancer type: Lung']}, 'Lung'),
            ({'characteristics_ch1': ['primary tumor: PDAC']}, 'PDAC'),
            ({'characteristics_ch1': ['cell type: Chronic myeloid leukemia']}, 'leukemia'),
            ({'characteristics_ch1': ['diagnosis: metastatic colorectal cancer to the liver']}, ''),
            ({'source_name_ch1': ['liver adenocarcinoma metastasis from colorectal cancer']}, ''),
            ({'title': ['Normal colon control'], 'description': ['Compared with breast cancer data.']}, ''),
            ({'title': ['Biopsy from breast cancer patient'],
              'characteristics_ch1': ['cancer type: Breast', 'tissue: adjacent normal tissue']}, ''),
            ({'title': ['Hepatocytes from patients with hepatocellular carcinoma '
                        'accompanied by cirrhosis (representing cirrhotic liver tissue)'],
              'source_name_ch1': ['Liver']}, 'hepatocellular carcinoma'),
            ({'source_name_ch1': ['Cirrhotic liver tissue'],
              'characteristics_ch1': ['disease: hepatocellular carcinoma']}, 'hepatocellular carcinoma'),
            ({'title': ['Hepatocytes from a patient with hepatocellular carcinoma (representing healthy liver tissue)']}, ''),
            ({'title': ['HeLa untreated control'],
              'characteristics_ch1': ['cell type: cervical adenocarcinoma']}, 'cervical adenocarcinoma'),
            ({'source_name_ch1': ['Brain Metastasis'],
              'characteristics_ch1': ['primary tumor: Breast Cancer', 'group: Normal weighted']}, 'breast cancer'),
            ({'title': ['Hepatocellular carcinoma in cirrhotic liver']}, 'hepatocellular carcinoma'),
            ({'source_name_ch1': ['liver'], 'characteristics_ch1': ['diagnosis: colorectal liver metastasis']}, ''),
            ({'title': ['Colorectal tumor, no history of breast cancer']}, ''),
            ({'characteristics_ch1': ['history of cancer: melanoma', 'diagnosis: colon adenocarcinoma']}, ''),
            ({'characteristics_ch1': ['histologic type: normal appendiceal epithelium']}, ''),
            ({'title': ['Tumor sample 1']}, ''),
        ]
        for sample, expected in cases:
            with self.subTest(sample=sample):
                self.assertEqual(geo.other_cancer_label(sample), expected)

    def test_fallback_recognizes_crc_and_excludes_appendiceal_histology(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        row = {'title': 'Single-cell RNA sequencing of appendiceal adenocarcinoma', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling',
               'geo_overall_design': 'Three patients with peritoneal metastases from AA and one from CRC.'}
        samples = {
            'GSM10161468': {'title': ['Grade 2.5 Mucinous AA'],
                            'characteristics_ch1': ['histologic type: Mucinous appendiceal']},
            'GSM10161469': {'title': ['Grade 3 Goblet cell AA'],
                            'characteristics_ch1': ['histologic type: Goblet cell appendiceal']},
        }
        phrases = geo.study_search_phrases(config)
        for gsm, sample in samples.items():
            with self.subTest(gsm=gsm):
                result = geo.screen_study(row, config, phrases, lambda: {gsm: sample})
                self.assertEqual(result[:3], ('excluded', 'non_colorectal_cancer', gsm))
                self.assertIn('appendiceal', result[3])
        generic = {'GSM10161470': {'title': ['Biopsy']}}
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: generic)[0], 'eligible')
        row['title'] = 'CRC and AA study'
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: samples)[:2],
                         ('excluded', 'non_colorectal_cancer'))

    def test_search_checks_title_first_and_screens_samples_on_fallback(self):
        assay = 'Expression profiling by high throughput sequencing'
        config = {'species': 'Homo sapiens', 'assay': assay, 'search_terms': ['colorectal cancer']}
        series_records = {
            'GSE1': ('A mixed cohort', 'Colorectal cancer and breast cancer biopsies', ('GSM1', 'GSM2')),
            'GSE2': ('A biopsy cohort', 'Tumor biopsies', ('GSM3',)),
            'GSE3': ('COLORECTAL-Cancer study', 'Cancer biopsies', ('GSM4',)),
            'GSE4': ('A treatment study', 'Biopsies from colorectal cancer patients', ('GSM5',)),
            'GSE5': ('An expression study', 'Tumor biopsies', ('GSM6',)),
            'GSE6': ('Colorectal cancer by array', 'Tumor biopsies', ('GSM7',)),
        }

        def series(gse, before_request=None):
            title, design, gsm_ids = series_records[gse]
            experiment_type = 'Expression profiling by array' if gse == 'GSE6' else assay
            return '\n'.join([
                f'^SERIES = {gse}', f'!Series_title = {title}', f'!Series_type = {experiment_type}',
                '!Series_sample_organism = Homo sapiens', f'!Series_overall_design = {design}',
                *(f'!Series_sample_id = {gsm}' for gsm in gsm_ids),
            ])

        metadata_by_gse = {
            'GSE1': ('^SAMPLE = GSM1\n!Sample_title = Colorectal cancer\n'
                     '^SAMPLE = GSM2\n!Sample_title = Biopsy\n!Sample_characteristics_ch1 = diagnosis: Breast cancer'),
            'GSE2': '^SAMPLE = GSM3\n!Sample_title = Tumor sample 1',
            'GSE4': '^SAMPLE = GSM5\n!Sample_title = Normal colon control',
            'GSE5': ('^SAMPLE = GSM6\n!Sample_title = Liver metastasis\n'
                     '!Sample_characteristics_ch1 = diagnosis: metastatic colorectal cancer'),
        }
        accessions = ('GSE6', 'GSE1', 'GSE2', 'GSE3', 'GSE4', 'GSE5')
        with TemporaryDirectory() as root:
            output = Path(root) / 'catalog.csv'
            command = ['fetch_geo_data.py', 'search', '--limit', '3', '--output', str(output)]
            with patch('sys.argv', command), patch.object(geo, 'load_search_config', return_value=config), patch.object(
                geo, 'search_accessions', return_value=iter(accessions)
            ), patch.object(geo, 'fetch_geo_series', side_effect=series) as fetch_series, patch.object(
                geo, 'request_geo_text', side_effect=lambda gse, *_: metadata_by_gse[gse]
            ) as request_samples:
                self.assertEqual(geo.main(), 0)
            self.assertCountEqual([call.args[0] for call in fetch_series.call_args_list], accessions)
            self.assertCountEqual([call.args[:2] for call in request_samples.call_args_list],
                                  [(gse, 'gsm') for gse in metadata_by_gse])
            with output.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual([row['gse'] for row in csv.DictReader(stream)], ['GSE3', 'GSE4', 'GSE5'])

    def test_audit_reports_exclusions_and_unverified_studies_without_editing_inputs(self):
        assay = 'Expression profiling by high throughput sequencing'
        config = {'species': 'Homo sapiens', 'assay': assay, 'search_terms': ['colorectal cancer']}
        base = dict(title='Biopsies', sample_count='1', geo_overall_design='Tissue profiling',
                    geo_species='Homo sapiens', geo_experiment_type=assay)
        studies = [
            dict(base, gse='GSE1', title='Colorectal cancer'),
            dict(base, gse='GSE2', geo_overall_design='Colorectal cancer and other cancers'),
            dict(base, gse='GSE3'),
            dict(base, gse='GSE4'),
            dict(base, gse='GSE5'),
            dict(base, gse='GSE6', title='Colorectal cancer', geo_experiment_type='Expression profiling by array'),
        ]
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            samples = Path(root) / 'samples.csv'
            report = Path(root) / 'report.csv'
            with catalog.open('w', encoding='utf-8-sig', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=geo.FIELDS)
                writer.writeheader()
                writer.writerows(studies)
            samples.write_text(
                'gsm,gse_ids,title,source_name,characteristics,description\n'
                'GSM2,"[""GSE2""]",Biopsy,,diagnosis: Breast cancer,\n'
                'GSM5,"[""GSE5""]",Tumor sample 1,,,\n', encoding='utf-8-sig',
            )
            originals = catalog.read_bytes(), samples.read_bytes()

            def fetch_missing(gse, pace):
                if gse == 'GSE3':
                    return {'GSM3': {'title': ['Colorectal cancer biopsy']}}, ''
                self.assertEqual(gse, 'GSE4')
                raise ValueError('GEO returned incomplete sample metadata')

            command = ['fetch_geo_data.py', 'search', '--audit', '--input', str(catalog),
                       '--sample-metadata', str(samples), '--output', str(report)]
            with patch('sys.argv', command), patch.object(geo, 'load_search_config', return_value=config), patch.object(
                geo, 'fetch_study', side_effect=fetch_missing
            ) as fetch:
                self.assertEqual(geo.main(), 0)
            self.assertCountEqual([call.args[0] for call in fetch.call_args_list], ['GSE3', 'GSE4'])
            with report.open(encoding='utf-8-sig', newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([(r['gse'], r['status'], r['reason'], r['gsm']) for r in rows], [
                ('GSE2', 'excluded', 'non_colorectal_cancer', 'GSM2'),
                ('GSE4', 'unverified', 'sample_metadata_unavailable', ''),
                ('GSE5', 'excluded', 'no_search_phrase', ''),
                ('GSE6', 'excluded', 'assay_mismatch', ''),
            ])
            self.assertIn('breast cancer', rows[0]['detail'])
            with self.assertRaises(FileExistsError):
                geo.audit_catalog(catalog, samples, config, catalog)
            self.assertEqual((catalog.read_bytes(), samples.read_bytes()), originals)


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
        self.assertIn('GSM10159031: Raw read counts.', result['count_evidence'])
        self.assertTrue(result['count_evidence'].startswith('unknown.tsv.gz'))

    def test_generic_count_matrix_with_unconventional_extension(self):
        result = self.screen(series_files=['GeneMat.results.gz'], descriptions=['Count Matrix for all samples'])
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertTrue(result['count_evidence'].startswith('GeneMat.results.gz'))

    def test_normalized_enrichment_scores_are_not_normalized_expression(self):
        result = self.screen(series_files=['gseapy.report.csv.gz', 'counts_rep1.xlsx.gz'], descriptions=[
            'gseapy.report.csv contains GSEA results including normalized enrichment scores.',
            'counts_rep1.xlsx contains gene symbols and counts for each replicate.'])
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertEqual(result['count_evidence'], 'counts_rep1.xlsx.gz')

    def test_generic_expression_table_retains_filename(self):
        result = self.screen(series_files=['GSE352606_expression_matrix.txt.gz'])
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertEqual(result['count_evidence'], 'GSE352606_expression_matrix.txt.gz')

    def test_no_supplement_still_has_explicit_evidence(self):
        result = self.screen()
        self.assertEqual(result['count_status'], 'no_count_file_found')
        self.assertIn('No supplementary files', result['count_evidence'])

    def test_super_series_evidence_is_relationship(self):
        result = geo.classify_counts('GSE352606', metadata='^SERIES = GSE352606\n!Series_relation = SuperSeries of: GSE352607')
        self.assertEqual(result['count_status'], 'super_series')
        self.assertEqual(result['count_evidence'], 'SuperSeries of: GSE352607')

    def test_matrix_only_study_uses_actual_matrix_filename(self):
        with patch.object(geo, 'geo_metadata', return_value='^SERIES = GSE352606'), patch.object(geo, 'series_matrices', return_value=[{'filename': 'GSE352606_series_matrix.txt.gz'}]):
            result = geo.classify_counts('GSE352606')
        self.assertEqual(result['count_status'], 'needs_review')
        self.assertIn('GSE352606_series_matrix.txt.gz', result['count_evidence'])

    def test_metadata_requests_reject_other_hosts_without_network(self):
        with self.assertRaises(ValueError):
            geo.open_geo_metadata(geo.Request('https://example.org/'), timeout=1)
        with self.assertRaises(ValueError):
            geo.GeoMetadataRedirect().redirect_request(geo.Request(geo.GEO_URL), None, 302, '', {}, 'https://example.org/')

    def test_series_first_uses_live_series_filename_and_matching_cached_note(self):
        series = ('^SERIES = GSE352606\n!Series_sample_id = GSM10159031\n!Series_sample_id = GSM10159032\n'
                  '!Series_supplementary_file = https://ftp.ncbi.nlm.nih.gov/GSE352606_RAW.tar')
        cache = {'GSE352606': {'GSM10159031': 'Supplementary files format and content: Raw gene-level read counts.'}}
        with patch.object(geo, 'geo_metadata', return_value=series), patch.object(geo, 'request_geo_text') as request:
            result = geo.classify_counts('GSE352606', sample_cache=cache, series_first=True)
        request.assert_not_called()
        self.assertEqual(result['count_status'], 'raw_counts_reported')
        self.assertEqual(result['count_evidence'], 'GSE352606_RAW.tar')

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


class BioSampleExportTests(unittest.TestCase):
    def test_material_uses_exact_biosample_or_geo_identifier(self):
        xml = b"""<BioSampleSet>
          <BioSample accession="SAMN10"><Attributes>
            <Attribute harmonized_name="cell_line">HT-29</Attribute>
            <Attribute attribute_name="culture conditions">xenograft</Attribute>
          </Attributes></BioSample>
          <BioSample accession="SAMN20"><Ids><Id db="GEO">GSM2</Id></Ids><Attributes>
            <Attribute harmonized_name="bio_material">patient-derived organoid</Attribute>
            <Attribute harmonized_name="tissue">colon</Attribute>
          </Attributes></BioSample>
          <BioSample accession="SAMN30"><Ids><Id db="GEO">GSM23</Id><Id db="SRA">GSM3</Id></Ids></BioSample>
        </BioSampleSet>"""

        def request(endpoint, params, read, **kwargs):
            if endpoint == 'esearch':
                self.assertEqual(params['term'], 'GSM2[Accession] OR GSM3[Accession]')
                return read(BytesIO(b'{"esearchresult":{"count":"2","idlist":["20","30"]}}'))
            self.assertEqual(endpoint, 'efetch')
            self.assertEqual(params['id'], '20,30,SAMN10')
            return read(BytesIO(xml))

        with patch.object(geo, 'request_entrez', side_effect=request):
            result = geo.fetch_biosample_batch({'GSM1': {'SAMN10'}, 'GSM2': set(), 'GSM3': set()}, None)
        self.assertEqual(result, {
            'GSM1': ('SAMN10', 'HT-29 (xenograft)'),
            'GSM2': ('SAMN20', 'patient-derived organoid'),
            'GSM3': ('', ''),
        })

    def test_sample_merge_enriches_legacy_checkpoint_and_retains_curated_fields(self):
        with TemporaryDirectory() as root:
            output = Path(root) / 'samples.csv'
            output.write_text('gsm,gse_ids,title,sample_class\nGSM1,"[""GSE1""]",Curated title,tissue\n',
                              encoding='utf-8')
            checkpoint = output.with_suffix('.gse.checkpoint.sqlite')
            with closing(sqlite3.connect(checkpoint)) as database, database:
                database.execute('CREATE TABLE study_metadata (gse TEXT PRIMARY KEY, payload TEXT, error TEXT)')
                record = {'GSM1': {'title': ['Retrieved title'], 'characteristics_ch1': ['tissue: colon']}}
                database.execute('INSERT INTO study_metadata VALUES (?, ?, NULL)', ('GSE1', json.dumps(record)))
            command = ['fetch_geo_data.py', 'samples', 'GSE1', '--merge', '--output', str(output)]
            with patch('sys.argv', command), patch.object(geo, 'fetch_study') as fetch_study, patch.object(
                geo, 'fetch_biosample_batch', return_value={'GSM1': ('SAMN10', '')}
            ) as fetch_biosample:
                self.assertEqual(geo.main(), 0)
                self.assertEqual(geo.main(), 0)
            fetch_study.assert_not_called()
            self.assertEqual(fetch_biosample.call_count, 1)
            self.assertEqual(fetch_biosample.call_args.args[0], {'GSM1': set()})
            with output.open(encoding='utf-8-sig', newline='') as stream:
                row, = csv.DictReader(stream)
            self.assertEqual((row['gsm'], row['title'], row['sample_class']), ('GSM1', 'Curated title', 'tissue'))
            self.assertEqual((row['biosample'], row['biological_material']), ('SAMN10', 'colon'))

    def test_sample_export_retains_direct_links_and_retries_failed_material_lookup(self):
        series = '^SERIES = GSE1\n!Series_sample_id = GSM1'
        samples = ('^SAMPLE = GSM1\n!Sample_title = sample\n!Sample_relation = SRA: SRX1 SAMN99\n'
                   '!Sample_relation = BioSample: https://www.ncbi.nlm.nih.gov/biosample/SAMN10')
        with TemporaryDirectory() as root:
            output = Path(root) / 'samples.csv'
            command = ['fetch_geo_data.py', 'samples', 'GSE1', '--output', str(output)]
            with patch('sys.argv', command), patch.object(geo, 'geo_metadata', return_value=series), patch.object(
                geo, 'request_geo_text', return_value=samples
            ), patch.object(
                geo, 'fetch_biosample_batch', side_effect=[OSError('temporary failure'), {'GSM1': ('SAMN10', 'HT-29')}]
            ) as fetch_biosample:
                self.assertEqual(geo.main(), 1)
                with output.open(encoding='utf-8-sig', newline='') as stream:
                    row, = csv.DictReader(stream)
                self.assertEqual((row['biosample'], row['biological_material']), ('SAMN10', ''))
                self.assertEqual(geo.main(), 0)
            self.assertEqual([call.args[0] for call in fetch_biosample.call_args_list],
                             [{'GSM1': {'SAMN10'}}, {'GSM1': {'SAMN10'}}])
            with output.open(encoding='utf-8-sig', newline='') as stream:
                row, = csv.DictReader(stream)
            self.assertEqual((row['biosample'], row['biological_material']), ('SAMN10', 'HT-29'))

    def test_backfill_checks_geo_for_missing_reciprocal_biosample_ids(self):
        series = '^SERIES = GSE1\n!Series_sample_id = GSM1\n!Series_sample_id = GSM2'
        samples = ('^SAMPLE = GSM1\n!Sample_title = sample1\n!Sample_relation = BioSample: SAMN10\n'
                   '^SAMPLE = GSM2\n!Sample_title = sample2')
        with TemporaryDirectory() as root:
            output = Path(root) / 'samples.csv'
            output.write_text('gsm,gse_ids,source_name\nGSM2,"[""GSE1""]",colon\nGSM1,"[""GSE1""]",RNA\n',
                              encoding='utf-8')
            command = ['fetch_geo_data.py', 'samples', '--biosample-only', '--output', str(output)]
            bio_results = [{'GSM1': ('', ''), 'GSM2': ('', '')}, {'GSM1': ('SAMN10', 'HCT116')}]
            with patch('sys.argv', command), patch.object(
                geo, 'geo_metadata', return_value=series
            ) as fetch_series, patch.object(geo, 'request_geo_text', return_value=samples), patch.object(
                geo, 'fetch_biosample_batch', side_effect=bio_results
            ) as fetch_biosample:
                self.assertEqual(geo.main(), 0)
                self.assertEqual(geo.main(), 0)
            fetch_series.assert_called_once()
            self.assertEqual(fetch_biosample.call_args.args[0], {'GSM1': {'SAMN10'}})
            with output.open(encoding='utf-8-sig', newline='') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([(row['gsm'], row['biosample'], row['biological_material']) for row in rows],
                             [('GSM2', '', 'colon'), ('GSM1', 'SAMN10', 'HCT116')])


class SequencingTypeTests(unittest.TestCase):
    def test_ribo_seq_uses_sample_evidence(self):
        base = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'}
        for fields in (
            {'title': 'Cycloheximide treated HCT116', 'description': 'RIBO-seq\nHCT116_CHX_1'},
            {'library_strategy': 'Ribo-Seq'},
            {'characteristics': 'material: ribosome-protected fragments,treatment: PBS'},
            {'library_strategy': 'OTHER', 'data_processing': 'Library strategy: Ribo-seq\nReads were aligned.'},
        ):
            with self.subTest(fields=fields):
                self.assertEqual(geo.classify_seq_type({**base, **fields}), geo.RIBO_SEQ)

        shared = 'For Ribo-seq experiments, reads were mapped using STAR.'
        self.assertEqual(geo.classify_seq_type({**base, 'title': 'Bulk RNA-seq control',
                                               'data_processing': shared}), geo.BULK_SEQ)
        self.assertEqual(geo.classify_seq_type({**base, 'title': 'Disome-seq', 'library_strategy': 'OTHER',
                                               'data_processing': 'Library strategy: Ribo-Seq'}), geo.UNKNOWN_SEQ)
        for fields in (
            {'title': 'WT_Ctrl_IN_rep1', 'characteristics': 'material: Input,treatment: PBS',
             'description': 'Ribo_Seq_HCT116.csv'},
            {'title': 'Riboseq_RNA_APCdef_shCTR_rep1', 'data_processing': 'Library strategy: Ribo-seq'},
            {'description': 'Ribo_Seq_HCT116.csv'},
        ):
            with self.subTest(fields=fields):
                self.assertNotEqual(geo.classify_seq_type({**base, **fields}), geo.RIBO_SEQ)

    def test_ribo_seq_in_shared_study_allows_bulk_fallback(self):
        base = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic', 'gse_ids': '["GSE1"]'}
        rows = {'GSM1': {**base, 'description': 'Ribo-seq'}, 'GSM2': dict(base)}
        geo.label_seq_types(rows, {}, {})
        self.assertEqual(rows['GSM1']['seq_type'], geo.RIBO_SEQ)
        self.assertEqual(rows['GSM2']['seq_type'], geo.BULK_SEQ)

    def test_classifies_explicit_rna_methods_and_leaves_other_assays_unknown(self):
        example = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'}
        cases = [
            ({'data_processing': 'Cell Ranger processed Chromium single cell 3’ RNA-seq output.'}, '',
             geo.SINGLE_CELL_SEQ),
            ({'data_processing': 'Cell Ranger generated a gene-by-cell count matrix from cell barcodes.'}, '',
             geo.SINGLE_CELL_SEQ),
            ({}, 'RNA was extracted from each pellet. RNA-seq libraries were prepared for sequencing.',
             geo.BULK_SEQ),
            ({}, 'Isolated total RNA (2 μg) was used in reverse transcription. A sequencing library was prepared.',
             geo.BULK_SEQ),
            ({}, 'RNA was extracted from tissue using TRIzol. A NEBNext® Ultra™ RNA Library Prep Kit was used.',
             geo.BULK_SEQ),
            ({'library_source': 'transcriptomic single cell'}, '10x Chromium single-nucleus RNA sequencing.',
             geo.SINGLE_CELL_SEQ),
            ({}, '10x Chromium single-nucleus RNA sequencing.', geo.UNKNOWN_SEQ),
            ({'library_source': 'transcriptomic single cell'}, 'Visium spatial transcriptomics and Space Ranger.',
             geo.UNKNOWN_SEQ),
            ({'data_processing': 'We compared the data with a publicly available single-cell RNA-seq dataset.'}, '',
             geo.UNKNOWN_SEQ),
            ({'library_strategy': 'ATAC-seq', 'description': 'Paired single-cell RNA-seq.'}, '', geo.UNKNOWN_SEQ),
            ({'data_processing': 'Read counts were generated using UMIs and sample barcodes.'}, '', geo.BULK_SEQ),
        ]
        for fields, protocol, expected in cases:
            with self.subTest(fields=fields, protocol=protocol):
                self.assertEqual(geo.classify_seq_type({**example, **fields}, protocol), expected)

    def test_single_cell_source_identifies_rna_library_in_mixed_study(self):
        row = {'library_strategy': 'RNA-Seq', 'library_source': 'Transcriptomic Single Cell',
               'title': 'Tumor GEX', 'molecule': 'nuclear RNA',
               'data_processing': 'Bulk RNA-seq data were quantified with Kallisto.'}
        self.assertEqual(geo.classify_seq_type(row, designs=['Visium spatial transcriptomics of adjacent tissue.']),
                         geo.SINGLE_CELL_SEQ)
        for fields in ({'library_strategy': 'ATAC-seq'}, {'library_strategy': 'Bulk RNA-Seq'},
                       {'title': 'Matched tumor bulk RNA-seq'}, {'title': 'Matched tumor Visium HD'}):
            with self.subTest(fields=fields):
                self.assertEqual(geo.classify_seq_type({**row, **fields}), geo.UNKNOWN_SEQ)

    def test_study_fallback_requires_unambiguous_design(self):
        row = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'}
        self.assertEqual(geo.classify_seq_type(row, designs=['Bulk RNA-sequencing of matched tumor samples.']),
                         geo.BULK_SEQ)
        for design in ('Bulk and single-cell RNA sequencing of matched tumor samples.',
                       'Single-cell RNA-seq was performed on a subset of the samples.',
                       'Bulk RNA-seq of tissue. Single-cell RNA-seq of matched organoids.'):
            with self.subTest(design=design):
                self.assertEqual(geo.classify_seq_type(row, designs=[design]), geo.UNKNOWN_SEQ)

    def test_conventional_cdna_library_and_per_sample_counts_support_bulk(self):
        protocol = ('Total RNA was isolated with the RNeasy Mini Kit. Each cDNA library was prepared '
                    'with the NEBNext first-strand synthesis and second-strand synthesis modules.')
        row = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic',
               'data_processing': 'The count table includes an RPKM value for each sample.'}
        self.assertEqual(geo.classify_seq_type(row, protocol), geo.BULK_SEQ)
        self.assertEqual(geo.classify_seq_type({**row, 'data_processing': ''}, protocol, allow_fallback=False),
                         geo.UNKNOWN_SEQ)
        row['data_processing'] += ' The values were generated by pseudobulk aggregation.'
        self.assertEqual(geo.classify_seq_type(row, protocol), geo.UNKNOWN_SEQ)

    def test_cdna_from_total_mrna_of_all_cells_supports_bulk(self):
        row = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'}
        protocol = ('Total mRNA was isolated from all cells using an RNA extraction kit '
                    'and converted to cDNA using a double-stranded cDNA synthesis kit.')
        self.assertEqual(geo.classify_seq_type(row, protocol), geo.BULK_SEQ)
        for wording in ('each single cell', 'all cells individually'):
            self.assertEqual(geo.classify_seq_type(row, protocol.replace('all cells', wording)), geo.UNKNOWN_SEQ)

    def test_transcriptomic_bulk_default_respects_other_assay_evidence(self):
        row = {'library_strategy': 'RNA-Seq', 'library_source': ' Transcriptomic '}
        self.assertEqual(geo.classify_seq_type(row), geo.BULK_SEQ)
        self.assertEqual(geo.classify_seq_type(row, designs=['Single-cell RNA-seq of matched tissue.']),
                         geo.SINGLE_CELL_SEQ)
        for fields in (
            {'library_strategy': 'RIP-Seq'},
            {'library_source': 'other'},
            {'data_processing': 'Processed with Cell Ranger.'},
            {'data_processing': 'Gene expression was summarized as pseudobulk.'},
            {'source_name': 'isolated nuclei'},
            {'title': 'Targeted TCR-seq library'},
        ):
            with self.subTest(fields=fields):
                self.assertEqual(geo.classify_seq_type({**row, **fields}), geo.UNKNOWN_SEQ)
        self.assertEqual(geo.classify_seq_type(row, designs=['Visium spatial transcriptomics of tissue.']),
                         geo.UNKNOWN_SEQ)

    def test_bulk_default_does_not_override_study_or_neighboring_gsm_evidence(self):
        base = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic', 'gse_ids': '["GSE1"]'}
        rows = {'GSM1': {**base, 'seq_type': geo.BULK_SEQ}, 'GSM2': dict(base)}
        geo.label_seq_types(rows, {}, {'GSE1': 'Single-cell RNA-seq of matched tissue.'}, selected={'GSM2'})
        self.assertEqual(rows['GSM1']['seq_type'], geo.BULK_SEQ)
        self.assertEqual(rows['GSM2']['seq_type'], geo.SINGLE_CELL_SEQ)

        rows = {
            'GSM1': {**base, 'title': 'Single-cell RNA-seq', 'seq_type': geo.SINGLE_CELL_SEQ},
            'GSM2': dict(base),
            'GSM3': {**base, 'gse_ids': '["GSE2"]'},
        }
        geo.label_seq_types(rows, {}, {}, selected={'GSM2', 'GSM3'})
        self.assertEqual(rows['GSM2']['seq_type'], geo.UNKNOWN_SEQ)
        self.assertEqual(rows['GSM3']['seq_type'], geo.BULK_SEQ)

    def test_sample_export_uses_extraction_protocol_and_detects_mixed_study(self):
        series = ('^SERIES = GSE1\n!Series_sample_id = GSM1\n!Series_sample_id = GSM2\n'
                  '!Series_overall_design = Bulk RNA-seq of matched tumor samples.')
        samples = (
            '^SAMPLE = GSM1\n!Sample_title = sample1\n!Sample_library_strategy = RNA-Seq\n'
            '!Sample_extract_protocol_ch1 = Libraries used the Chromium Single Cell 3′ kit.\n'
            '^SAMPLE = GSM2\n!Sample_title = sample2\n!Sample_library_strategy = RNA-Seq\n'
        )
        with TemporaryDirectory() as root:
            output = Path(root) / 'samples.csv'
            command = ['fetch_geo_data.py', 'samples', 'GSE1', '--output', str(output)]
            with patch('sys.argv', command), patch.object(geo, 'geo_metadata', return_value=series), patch.object(
                geo, 'request_geo_text', return_value=samples
            ), patch.object(geo, 'fetch_biosample_batch', return_value={'GSM1': ('', ''), 'GSM2': ('', '')}):
                self.assertEqual(geo.main(), 0)
            with output.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual({row['gsm']: row['seq_type'] for row in csv.DictReader(stream)},
                                 {'GSM1': geo.SINGLE_CELL_SEQ, 'GSM2': geo.UNKNOWN_SEQ})

    def test_seq_type_backfill_preserves_rows_and_reuses_protocols(self):
        samples = ('^SAMPLE = GSM1\n!Sample_title = sample1\n'
                   '!Sample_extract_protocol_ch1 = Libraries used the Chromium Single Cell 3′ kit.\n')
        with TemporaryDirectory() as root:
            output = Path(root) / 'samples.csv'
            output.write_text(
                'gsm,gse_ids,title,library_strategy,library_source,biosample\n'
                'GSM2,"[""GSE1""]",curated other assay,Hi-C,genomic,SAMN20\n'
                'GSM1,"[""GSE1""]",curated title,RNA-Seq,transcriptomic,SAMN10\n',
                encoding='utf-8',
            )
            columns, original = geo.read_sample_export(output)
            command = ['fetch_geo_data.py', 'samples', '--seq-type-only', '--output', str(output)]
            with patch('sys.argv', command), patch.object(geo, 'request_geo_text', return_value=samples) as request:
                self.assertEqual(geo.main(), 0)
                first_pass = output.read_bytes()
                self.assertEqual(geo.main(), 0)
            request.assert_called_once()
            self.assertEqual(output.read_bytes(), first_pass)
            fields, rows = geo.read_sample_export(output)
            self.assertEqual(fields, [*columns, 'seq_type'])
            self.assertEqual(list(rows), list(original))
            self.assertEqual(rows['GSM2'].pop('seq_type'), geo.UNKNOWN_SEQ)
            self.assertEqual(rows['GSM1'].pop('seq_type'), geo.SINGLE_CELL_SEQ)
            self.assertEqual(rows, original)


if __name__ == '__main__':
    unittest.main()
