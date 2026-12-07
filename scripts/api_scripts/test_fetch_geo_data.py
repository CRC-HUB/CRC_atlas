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
import supp_file_checker as supp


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


class LibraryDiscoveryFiltersTests(unittest.TestCase):
    base_config = ('species: Homo sapiens\n'
                   'assay: expression profiling by high throughput sequencing\n'
                   'search_terms: [colorectal cancer]\n')

    def config(self, extra=''):
        with TemporaryDirectory() as root:
            path = Path(root) / 'geo_search.yaml'
            path.write_text(self.base_config + extra, encoding='utf-8')
            return geo.load_search_config(path)

    @staticmethod
    def sample(source=None, strategy=None, **fields):
        record = {'title': ['Colorectal cancer biopsy'], **fields}
        if source is not None:
            record['library_source'] = [source]
        if strategy is not None:
            record['library_strategy'] = [strategy]
        return record

    def screen(self, config, samples):
        row = {'gse': 'GSE1', 'title': 'Colorectal cancer profiling',
               'geo_species': 'Homo sapiens', 'geo_experiment_type': config['assay'],
               'geo_overall_design': 'Matched tumor and normal biopsies.'}
        return geo.screen_study(row, config, geo.study_search_phrases(config), lambda: samples)

    def test_old_and_disabled_configs_leave_entrez_query_unchanged(self):
        original = self.config()
        disabled = self.config('library_source: []\nlibrary_strategy: null\n')
        selected = self.config('library_source: [Transcriptomic, Transcriptomic single cell]\n'
                               'library_strategy: [Conventional RNA-seq, Single-cell and single-nucleus]\n')
        self.assertEqual(disabled, original)
        self.assertEqual(selected['library_source'], ['TRANSCRIPTOMIC', 'TRANSCRIPTOMIC SINGLE CELL'])
        self.assertEqual(selected['library_strategy'], ['RNA-Seq', 'ssRNA-Seq', 'scRNA-seq', 'snRNA-Seq'])
        self.assertEqual(geo.build_search_query(original), geo.build_search_query(selected))

    def test_strategy_selector_covers_all_48_strategies(self):
        groups = geo.GEO_LIBRARY_STRATEGY_GROUPS
        strategies = [strategy for category in groups.values() for values in category.values() for strategy in values]
        self.assertEqual(len(strategies), 48)
        self.assertEqual(len(set(map(geo.normalize_seq_text, strategies))), 48)
        self.assertCountEqual(geo.resolve_library_filter('test', 'library_strategy', list(groups)), strategies)
        for category in groups.values():
            for subcategory, values in category.items():
                self.assertEqual(geo.resolve_library_filter('test', 'library_strategy', subcategory), list(values))
                for value in values:
                    self.assertEqual(geo.resolve_library_filter('test', 'library_strategy', value), [value])
        config = self.config('library_strategy: [Transcriptomics, RNA-Seq, Conventional RNA-seq]\n')
        self.assertEqual(len(config['library_strategy']), 13)

    def test_invalid_library_selectors_are_rejected(self):
        for extra in ('library_source: 123\n', 'library_source: [Transcriptomic, false]\n',
                      'library_source: nonexistent\n', 'library_strategy: Conventional RNA sequencing\n',
                      'library_strategy: ""\n', 'unknown_filter: test\n'):
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                self.config(extra)

    def test_same_gsm_must_satisfy_both_filters_and_other_cohorts_still_exclude(self):
        config = self.config('library_source: Transcriptomic\nlibrary_strategy: Conventional RNA-seq\n')
        cross_sample = {'GSM1': self.sample('transcriptomic', 'ATAC-seq'),
                        'GSM2': self.sample('genomic', 'RNA-Seq')}
        self.assertEqual(self.screen(config, cross_sample)[:2], ('excluded', 'library_filter_mismatch'))
        mixed = {**cross_sample, 'GSM3': self.sample('TRANSCRIPTOMIC', 'rna-seq')}
        self.assertEqual(self.screen(config, mixed)[0], 'eligible')
        mixed['GSM4'] = self.sample('transcriptomic', 'RNA-Seq', characteristics_ch1=['diagnosis: Breast cancer'])
        self.assertEqual(self.screen(config, mixed)[:3], ('excluded', 'non_colorectal_cancer', 'GSM4'))

    def test_library_source_is_exact_and_multiple_values_are_alternatives(self):
        samples = {'GSM1': self.sample('transcriptomic single cell', 'snRNA-seq')}
        self.assertEqual(self.screen(self.config('library_source: transcriptomic\n'), samples)[:2],
                         ('excluded', 'library_filter_mismatch'))
        config = self.config('library_source: [Transcriptomic, TranscriptOMIC single cell]\n'
                             'library_strategy: [Conventional RNA-seq, Single-cell and single-nucleus]\n')
        self.assertEqual(self.screen(config, samples)[0], 'eligible')
        # An older single-cell experiment can still report the generic RNA-Seq strategy.
        samples = {'GSM1': self.sample('transcriptomic single cell', 'RNA-Seq')}
        self.assertEqual(self.screen(config, samples)[0], 'eligible')
        self.assertEqual(self.screen(self.config('library_strategy: Single-cell and single-nucleus\n'), samples)[:2],
                         ('excluded', 'library_filter_mismatch'))

    def test_missing_annotations_are_unverified_not_other(self):
        config = self.config('library_source: Transcriptomic\nlibrary_strategy: OTHER\n')
        for samples in ({}, {'GSM1': self.sample('transcriptomic')},
                        {'GSM1': self.sample('transcriptomic', 'not reported')}):
            with self.subTest(samples=samples):
                self.assertEqual(self.screen(config, samples)[:2], ('unverified', 'library_metadata_unavailable'))
        self.assertEqual(self.screen(config, {'GSM1': self.sample('genomic')})[:2],
                         ('excluded', 'library_filter_mismatch'))
        self.assertEqual(self.screen(config, {'GSM1': self.sample('transcriptomic', 'other')})[0], 'eligible')

    def test_discovery_fills_eligible_quota_using_the_already_retrieved_gsm_data(self):
        config = self.config('library_source: Transcriptomic\nlibrary_strategy: Conventional RNA-seq\n')
        records = {'GSE1': {'GSM1': self.sample('genomic', 'ATAC-seq')},
                   'GSE2': {'GSM2': self.sample('transcriptomic')},
                   'GSE3': {'GSM3': self.sample('transcriptomic', 'RNA-Seq')}}

        def series(gse, before_request=None):
            return '\n'.join([f'^SERIES = {gse}', '!Series_title = Colorectal cancer profiling',
                              '!Series_sample_organism = Homo sapiens', f'!Series_type = {config["assay"]}',
                              *(f'!Series_sample_id = {gsm}' for gsm in records[gse])])

        with patch.object(supp, 'check_rna_seq', return_value={'has_rna_seq_counts': True}), patch.object(geo, 'fetch_geo_series', side_effect=series), patch.object(
            geo, 'fetch_study', side_effect=lambda gse, pace, series: (records[gse], ('', ''))
        ) as fetch_samples:
            rows = geo.retrieve_studies(iter(records), set(), 1, config=config)
        self.assertEqual([row['gse'] for row in rows], ['GSE3'])
        self.assertCountEqual([call.args[0] for call in fetch_samples.call_args_list], records.keys())

    def test_rna_seq_file_gate_precedes_crc_screen_and_rejects_unverified_files(self):
        config = self.config('library_source: Transcriptomic\nlibrary_strategy: Conventional RNA-seq\n')
        accessions = ['GSE1', 'GSE2', 'GSE3', 'GSE4', 'GSE5', 'GSE6']
        evidence = {
            'GSE1': {'has_rna_seq_counts': False, 'has_rsem_expected_counts': False},
            'GSE2': {'has_rna_seq_counts': True, 'has_rsem_expected_counts': False},
            'GSE3': {'has_rna_seq_counts': False, 'has_rsem_expected_counts': True},
            'GSE4': {'has_rna_seq_counts': False, 'has_rsem_expected_counts': False,
                     'has_normalized_expression': True},
            'GSE5': {'has_rna_seq_counts': True},
        }
        events = []

        def count_check(gse, pace):
            events.append((gse, 'files'))
            if gse == 'GSE6':
                raise OSError('temporary lookup failure')
            return evidence[gse]

        def series(gse, before_request=None):
            events.append((gse, 'series'))
            return '\n'.join([f'^SERIES = {gse}', '!Series_title = Colorectal cancer profiling',
                              '!Series_sample_organism = Homo sapiens', f'!Series_type = {config["assay"]}',
                              '!Series_sample_id = GSM1'])

        def samples(gse, pace, series):
            # The only implemented strategy must match the actual GSM, even
            # when the selected category also includes an unsupported strategy.
            return {'GSM1': self.sample('transcriptomic', 'ssRNA-Seq' if gse == 'GSE5' else 'RNA-Seq')}, ('', '')

        original_screen = geo.screen_study

        def screen(row, *args, **kwargs):
            events.append((row['gse'], 'crc'))
            return original_screen(row, *args, **kwargs)

        with patch.object(supp, 'check_rna_seq', side_effect=count_check), \
             patch.object(geo, 'fetch_geo_series', side_effect=series), \
             patch.object(geo, 'fetch_study', side_effect=samples), \
             patch.object(geo, 'screen_study', side_effect=screen):
            rows = geo.retrieve_studies(iter(accessions), set(), None, config=config)
        self.assertEqual([row['gse'] for row in rows], ['GSE2', 'GSE3'])
        for gse in ('GSE1', 'GSE4', 'GSE6'):
            self.assertEqual([event for accession, event in events if accession == gse], ['files'])
        for gse in ('GSE2', 'GSE3', 'GSE5'):
            self.assertEqual([event for accession, event in events if accession == gse], ['files', 'series', 'crc'])

    def test_file_gated_discovery_requires_a_supported_strategy(self):
        for config in (self.config(), self.config('library_strategy: Single-cell and single-nucleus\n')):
            with self.subTest(config=config), patch.object(supp, 'check_rna_seq') as check, \
                 patch.object(geo, 'fetch_geo_series') as fetch:
                with self.assertRaisesRegex(ValueError, 'supports only RNA-Seq'):
                    geo.retrieve_studies(iter(['GSE1']), set(), 1, config=config)
                check.assert_not_called()
                fetch.assert_not_called()

    def test_catalog_audit_reuses_library_metadata_or_fetches_when_columns_absent(self):
        config = self.config('library_source: Transcriptomic\nlibrary_strategy: Conventional RNA-seq\n')
        with TemporaryDirectory() as root:
            catalog, sample_csv = Path(root) / 'catalog.csv', Path(root) / 'samples.csv'
            with catalog.open('w', encoding='utf-8', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=geo.FIELDS)
                writer.writeheader()
                writer.writerow({'gse': 'GSE1', 'title': 'Colorectal cancer', 'sample_count': 1,
                                 'geo_species': 'Homo sapiens', 'geo_experiment_type': config['assay']})
            for present in (True, False):
                fields = ['gsm', 'gse_ids', 'title', 'source_name', 'characteristics', 'description']
                sample = {'gsm': 'GSM1', 'gse_ids': '["GSE1"]', 'title': 'Colorectal cancer biopsy'}
                if present:
                    fields.extend(geo.LIBRARY_FILTER_FIELDS)
                    sample.update(library_source='genomic', library_strategy='ATAC-seq')
                with sample_csv.open('w', encoding='utf-8', newline='') as stream:
                    writer = csv.DictWriter(stream, fieldnames=fields)
                    writer.writeheader()
                    writer.writerow(sample)
                report = Path(root) / f'report-{present}.csv'
                with patch.object(geo, 'fetch_study', return_value=(
                    {'GSM1': self.sample('transcriptomic', 'RNA-Seq')}, ('', '')
                )) as fetch:
                    self.assertEqual(geo.audit_catalog(catalog, sample_csv, config, report), 0)
                self.assertEqual(fetch.call_count, 0 if present else 1)
                _, rows = geo.read_catalog_rows(report)
                self.assertEqual([row['reason'] for row in rows], ['library_filter_mismatch'] if present else [])


class StudyDiscoveryTests(unittest.TestCase):
    def test_crc_fallback_is_used_only_after_title_and_design_are_insufficient(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Colorectal cancer profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        samples = {'GSM1': {'title': ['Tumor_A']}, 'GSM2': {'title': ['Normal_A']}}
        with patch.object(geo, 'crc_gsm_evidence', side_effect=AssertionError('Unexpected GSM relevance fallback')):
            self.assertEqual(geo.screen_study(row, config, phrases, lambda: samples)[:2],
                             ('eligible', 'series_title_match'))
            design = {**row, 'title': 'Tumor profiling', 'geo_overall_design': 'Biopsies from colorectal cancer patients.'}
            self.assertEqual(geo.screen_study(design, config, phrases, lambda: samples)[:2],
                             ('eligible', 'sample_screen_passed'))
            mixed = {**samples, 'GSM3': {'characteristics_ch1': ['diagnosis: Breast cancer']}}
            self.assertEqual(geo.screen_study(row, config, phrases, lambda: mixed)[:3],
                             ('excluded', 'non_colorectal_cancer', 'GSM3'))

    def test_crc_series_cohort_explains_generic_sample_labels(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling',
                  'search_terms': ['colorectal cancer', 'rectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling'}
        # Representative metadata patterns from GSE348945, GSE333629,
        # GSE289583, GSE157982 and GSE260661, respectively.
        cases = (
            ('Bulk RNA-seq profiling of paired colorectal cancer and adjacent tissues',
             'Ten matched pairs of cancer and adjacent tissue.', {
                 'GSM1': {'title': ['Normal_A'], 'source_name_ch1': ['intestine'],
                          'characteristics_ch1': ['tissue group: Normal']},
                 'GSM2': {'title': ['Tumor_A'], 'source_name_ch1': ['intestine'],
                          'characteristics_ch1': ['tissue group: Tumor']},
             }, 'series_title_match'),
            ('Plasma transcriptomic profiling',
             'RNA-seq profiling of plasma extracted from 6 LARC patients (3 pCR vs. 3 non-pCR).',
             {'GSM1': {'source_name_ch1': ['plasma'], 'characteristics_ch1': ['genotype: pCR']}},
             'sample_screen_passed'),
            ('Baseline tumor features in metastatic colorectal cancer',
             'RNA-seq profiling of tumor biopsies collected at baseline.',
             {'GSM1': {'title': ['Baseline biopsy'], 'source_name_ch1': ['Tumor biopsy']}},
             'series_title_match'),
            ('Scottish Colorectal Cancer Vitamin D Intervention Study',
             'Rectal biopsies taken pre- and post-supplementation.',
             {'GSM1': {'source_name_ch1': ['rectal biopsy'], 'characteristics_ch1': ['time point: pre']}},
             'series_title_match'),
            ('MicroRNA patterns during chemotherapy',
             'Expression profiling of plasma from patients with colorectal cancer who received FOLFOX.',
             {'GSM1': {'source_name_ch1': ['plasma'], 'characteristics_ch1': ['cycle: FOLFOX 2 cycles']}},
             'sample_screen_passed'),
        )
        for title, design, samples, reason in cases:
            with self.subTest(title=title):
                fields = {**row, 'title': title, 'geo_overall_design': design}
                with patch.object(geo, 'crc_gsm_evidence', side_effect=AssertionError('Unneeded GSM fallback')):
                    self.assertEqual(geo.screen_study(fields, config, phrases, lambda: samples)[:2],
                                     ('eligible', reason))
                    mixed = {**samples, 'GSM3': {'characteristics_ch1': ['diagnosis: Breast cancer']}}
                    self.assertEqual(geo.screen_study(fields, config, phrases, lambda: mixed)[:3],
                                     ('excluded', 'non_colorectal_cancer', 'GSM3'))

    def test_crc_clinical_abbreviations_require_clinical_context(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Expression profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        samples = {'GSM1': {'source_name_ch1': ['plasma']}}
        for design in ('Plasma from 6 LARC patients.', 'Biopsies from patients with LARC.',
                       'RNA samples from mCRC patients.'):
            with self.subTest(design=design):
                self.assertEqual(geo.screen_study({**row, 'geo_overall_design': design}, config, phrases,
                                                  lambda: samples)[:2], ('eligible', 'sample_screen_passed'))
        for design in ('LARC expression was measured.', 'No LARC patients were enrolled.',
                       'Plasma from non-LARC patients.', 'No patients with LARC were included.'):
            with self.subTest(design=design):
                self.assertEqual(geo.screen_study({**row, 'geo_overall_design': design}, config, phrases,
                                                  lambda: samples)[:2], ('excluded', 'no_search_phrase'))
        for label in ('diagnosis: LARC', 'cohort: mCRC'):
            with self.subTest(label=label):
                sample = {'source_name_ch1': ['plasma'], 'characteristics_ch1': [label]}
                self.assertEqual(geo.crc_gsm_evidence(sample, phrases[1]), 'direct')
                self.assertEqual(geo.screen_study(row, config, phrases, lambda: {'GSM1': sample})[:2],
                                 ('eligible', 'sample_screen_passed'))
        self.assertEqual(geo.crc_gsm_evidence({'description': ['LARC expression was measured.']}, phrases[1]), '')
        colon_only = {**config, 'search_terms': ['colon cancer']}
        self.assertEqual(geo.screen_study({**row, 'geo_overall_design': 'Plasma from LARC patients.'},
                                          colon_only, geo.study_search_phrases(colon_only), lambda: samples)[:2],
                         ('excluded', 'no_search_phrase'))

    def test_crc_anatomical_evidence_can_be_corroborated_without_requiring_a_tumor_label(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Expression profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        for label in ('intestine', 'rectal biopsy', 'normal colon', 'intestinal tissue', 'large bowel'):
            with self.subTest(label=label):
                sample = {'source_name_ch1': [label]}
                self.assertEqual(geo.crc_gsm_evidence(sample, phrases[1]), 'anatomical')
                for summary in ('We studied biopsies from colorectal cancer patients.',
                                'We collected samples from LARC patients.'):
                    self.assertEqual(geo.screen_study(row, config, phrases, lambda: {'GSM1': sample},
                                                      load_summary=lambda: summary)[:2],
                                     ('eligible', 'series_summary_match'))
                for summary in ('We analyzed healthy tissue.',
                                'We analyzed biopsies from donors without colorectal cancer.',
                                'We previously studied colorectal cancer. Here we profiled healthy tissue.'):
                    self.assertEqual(geo.screen_study(row, config, phrases, lambda: {'GSM1': sample},
                                                      load_summary=lambda: summary)[:2],
                                     ('excluded', 'no_search_phrase'))
        self.assertEqual(geo.crc_gsm_evidence({'source_name_ch1': ['small intestine']}, phrases[1]), '')
        sample = {'source_name_ch1': ['rectal biopsy']}
        self.assertEqual(geo.screen_study({**row, 'title': 'Gene expression in CRC'}, config, phrases,
                                          lambda: {'GSM1': sample})[:2], ('eligible', 'series_title_match'))

    def test_crc_gsm_fallback_recognizes_colorectal_tumor_and_structured_anatomic_labels(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Expression profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        cases = (
            {'title': ['Primary colorectal tumor']},
            {'source_name_ch1': ['Colon'], 'characteristics_ch1': ['tissue group: Tumor']},
            {'source_name_ch1': ['Rectum'], 'characteristics_ch1': ['disease state: Adenocarcinoma']},
            {'title': ['Tumor_A'], 'characteristics_ch1': ['site: Colorectal']},
            {'characteristics_ch1': ['tissue: rectal tumor']},
            {'description': ['Primary colorectal tumor biopsy']},
            {'source_name_ch1': ['Normal colon'], 'characteristics_ch1': ['diagnosis: colorectal cancer']},
        )
        for sample in cases:
            with self.subTest(sample=sample):
                self.assertEqual(geo.crc_gsm_evidence(sample, phrases[1]), 'direct')
                self.assertEqual(geo.screen_study(row, config, phrases, lambda: {'GSM1': sample})[:2],
                                 ('eligible', 'sample_screen_passed'))
        mixed = {'GSM1': cases[1], 'GSM2': {'characteristics_ch1': ['diagnosis: Pancreatic cancer']}}
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: mixed)[:3],
                         ('excluded', 'non_colorectal_cancer', 'GSM2'))

    def test_crc_gsm_fallback_does_not_infer_cancer_from_anatomy_or_unrelated_notes(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Expression profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        cases = (
            {'GSM1': {'source_name_ch1': ['Colon']}},
            {'GSM1': {'source_name_ch1': ['Intestine'], 'characteristics_ch1': ['tissue group: Tumor']}},
            {'GSM1': {'source_name_ch1': ['Colon'], 'characteristics_ch1': ['tissue group: Normal']}},
            {'GSM1': {'source_name_ch1': ['Colon']}, 'GSM2': {'title': ['Tumor'] }},
            {'GSM1': {'source_name_ch1': ['Colon'], 'characteristics_ch1': ['disease state: no tumor']}},
            {'GSM1': {'characteristics_ch1': ['diagnosis: history of colorectal cancer']}},
            {'GSM1': {'description': ['Previously published colorectal tumor data were compared.']}},
            {'GSM1': {'source_name_ch1': ['Colon'], 'characteristics_ch1': ['treatment: Tumor conditioned medium']}},
        )
        for samples in cases:
            with self.subTest(samples=samples):
                self.assertEqual(geo.screen_study(row, config, phrases, lambda: samples)[:2],
                                 ('excluded', 'no_search_phrase'))

    def test_crc_gsm_fallback_recognizes_known_crc_line_aliases_without_accepting_origin_alone(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Expression profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        for name in ('SW480_1', 'SW-620', 'HCT 116', 'HT-29', 'DLD-1', 'SW1116', 'Caco-2', 'COLO205', 'LoVo', 'RKO'):
            with self.subTest(name=name):
                sample = {'title': [name], 'characteristics_ch1': [f'cell line: {name}']}
                self.assertEqual(geo.crc_gsm_evidence(sample, phrases[1]), 'model')
                self.assertEqual(geo.screen_study(row, config, phrases, lambda: {'GSM1': sample},
                                                  load_summary=lambda: 'We investigated colorectal cancer progression.')[:2],
                                 ('eligible', 'series_summary_match'))
                self.assertEqual(geo.screen_study(row, config, phrases, lambda: {'GSM1': sample},
                                                  load_summary=lambda: 'We evaluated the sequencing platform.')[:2],
                                 ('excluded', 'crc_cell_line_only'))
        for name in ('HEK293T', 'NCM460', 'A549', 'SW4800'):
            with self.subTest(name=name):
                self.assertEqual(geo.crc_gsm_evidence({'source_name_ch1': [name]}, phrases[1]), '')
        self.assertEqual(geo.crc_gsm_evidence({'description': ['SW480 was used in a prior study.']}, phrases[1]), '')

    def test_crc_cell_line_reference_has_provenance_and_scoped_aliases(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        with geo.CRC_CELL_LINE_REFERENCE.open(encoding='utf-8-sig', newline='') as stream:
            records = list(csv.DictReader(stream))
        self.assertGreaterEqual(len(records), 100)
        self.assertEqual(len({row['cellosaurus_id'] for row in records}), len(records))
        for row in records:
            with self.subTest(line=row['name']):
                sample = {'characteristics_ch1': [f'cell line: {row["name"]}']}
                self.assertEqual(geo.crc_gsm_evidence(sample, phrases[1]), 'model')
                self.assertEqual(row['source_url'], 'https://www.cellosaurus.org/' + row['cellosaurus_id'])
        for name in ('SW48', 'SW-48', 'SW 48', 'SW1463', 'LS-513', 'LS 513', 'LS174T',
                     'SNU-C2A', 'HCT-GEO', 'COLO320DM', 'SW1222', 'LIM1863', 'CVCL_1724'):
            with self.subTest(name=name):
                self.assertEqual(geo.crc_gsm_evidence({'source_name_ch1': [name]}, phrases[1]), 'model')
        for value in ('GEO dataset', 'GEO', 'C10', 'Sample C75', 'SW4800', 'SW527',
                      'HCC-56', 'SW626', 'NCM460', 'Hs 255.T', 'HEK293T'):
            with self.subTest(value=value):
                self.assertEqual(geo.crc_gsm_evidence({'source_name_ch1': [value]}, phrases[1]), '')
        for value in ('GEO', 'C10', 'SW626'):
            self.assertEqual(geo.crc_gsm_evidence({'characteristics_ch1': [f'cell line: {value}']}, phrases[1]), 'model')

    def test_crc_plural_disease_titles_and_explicit_model_design(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling',
                  'search_terms': ['colorectal cancer', 'colorectal carcinoma', 'rectal adenocarcinoma']}
        phrases = geo.study_search_phrases(config)
        for phrase in ('colorectal cancers', 'colorectal carcinomas', 'rectal adenocarcinomas'):
            self.assertTrue(phrases[0].search(phrase), phrase)
        row = {'gse': 'GSE248558', 'title': 'Metabolic signatures of CMS3 colorectal cancers',
               'geo_species': 'Homo sapiens', 'geo_experiment_type': 'RNA profiling',
               'geo_overall_design': 'SW1463 and LS513 CRC cell lines were profiled.'}
        samples = {'GSM1': {'source_name_ch1': ['LS513']}, 'GSM2': {'source_name_ch1': ['SW1463']}}
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: samples)[:2], ('eligible', 'series_title_match'))
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: {**samples, 'GSM3': {
            'characteristics_ch1': ['diagnosis: Breast cancer']}})[:3], ('excluded', 'non_colorectal_cancer', 'GSM3'))
        self.assertEqual(geo.screen_study({**row, 'title': 'Sequencing workflow calibration'}, config, phrases,
                                          lambda: samples, load_summary=lambda: 'We evaluated the sequencing platform.')[:2],
                         ('excluded', 'crc_cell_line_only'))

    def test_sample_cancer_labels_distinguish_other_primaries_from_crc(self):
        cases = [
            ({'title': ['Sample_001, Breast cancer, biopsy']}, 'breast cancer'),
            ({'title': ['Appendiceal adenocarcinoma biopsy']}, 'appendiceal adenocarcinoma'),
            ({'source_name_ch1': ['Squamous Cell Carcinoma of Lung']}, 'carcinoma of lung'),
            ({'characteristics_ch1': ['tissue: bone, primary tumor: Prostate adenocarcinoma']},
             'prostate adenocarcinoma'),
            ({'source_name_ch1': ['PC3 DM'],
              'characteristics_ch1': ['cell line: PC3 DM', 'cell type: Prostatic adenocarcinoma']},
             'prostatic adenocarcinoma'),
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

    def test_disease_cohort_screen_preserves_normal_controls(self):
        for sample, expected in (
            ({'characteristics_ch1': ['clinical condition: Crohn\u2019s disease']}, 'crohn\u2019s disease'),
            ({'title': ['Rectal ulcerative colitis sample']}, 'ulcerative colitis'),
            ({'characteristics_ch1': ['disease state: UC']}, 'ulcerative colitis'),
            ({'characteristics_ch1': ['tissue: non-inflamed colon', 'clinical condition: Crohn disease']},
             'crohn disease'),
            ({'title': ['Non-IBD control'], 'characteristics_ch1': ['clinical condition: control']}, ''),
            ({'source_name_ch1': ['Normal colon'], 'characteristics_ch1': ['history of disease: Crohn disease']}, ''),
            ({'title': ['Adjacent normal tissue'], 'characteristics_ch1': ['diagnosis: no ulcerative colitis']}, ''),
            ({'characteristics_ch1': ['diagnosis: ulcerative colitis-associated colorectal cancer']}, ''),
            ({'title': ['Colorectal cancer biopsy'], 'description': ['Compared with ulcerative colitis data.']}, ''),
        ):
            with self.subTest(sample=sample):
                self.assertEqual(geo.other_disease_label(sample), expected)

        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        row = {'title': 'Colorectal cancer profiling', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': 'Tumor and adjacent normal biopsies.'}
        phrases = geo.study_search_phrases(config)
        controls = {'GSM1': {'title': ['Adjacent normal colon tissue']}, 'GSM2': {'title': ['Colorectal cancer biopsy']}}
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: controls)[0], 'eligible')
        mixed = {**controls, 'GSM3': {'characteristics_ch1': ['clinical condition: ulcerative colitis']}}
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: mixed)[:3],
                         ('excluded', 'non_crc_disease_cohort', 'GSM3'))
        row['geo_overall_design'] = 'Biopsies from patients with Crohn disease and matched normal tissues were profiled.'
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: controls)[:3],
                         ('excluded', 'non_crc_disease_cohort', ''))
        row['geo_overall_design'] = 'Healthy control samples were collected from patients with diverticulitis.'
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: controls)[0], 'eligible')

    def test_search_checks_title_first_and_screens_samples_on_fallback(self):
        assay = 'Expression profiling by high throughput sequencing'
        config = {'species': 'Homo sapiens', 'assay': assay, 'search_terms': ['colorectal cancer'],
                  'library_strategy': ['RNA-Seq']}
        series_records = {
            'GSE1': ('A mixed cohort', 'Colorectal cancer and breast cancer biopsies', ('GSM1', 'GSM2')),
            'GSE2': ('A biopsy cohort', 'Tumor biopsies', ('GSM3',)),
            'GSE3': ('COLORECTAL-Cancer study by single-cell RNA-seq', 'Cancer biopsies', ('GSM4',)),
            'GSE4': ('A treatment study', 'Bulk RNA-seq of biopsies from colorectal cancer patients', ('GSM5', 'GSM9')),
            'GSE5': ('An expression study', 'Tumor biopsies', ('GSM6',)),
            'GSE6': ('Colorectal cancer by array', 'Tumor biopsies', ('GSM7',)),
            'GSE7': ('Colorectal cancer expression study', 'Tumor biopsies', ('GSM8',)),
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
            'GSE3': ('^SAMPLE = GSM4\n!Sample_title = Treated tumor biopsy\n'
                     '!Sample_characteristics_ch1 = treatment: pembrolizumab'),
            'GSE4': ('^SAMPLE = GSM5\n!Sample_title = Biopsy 1\n!Sample_characteristics_ch1 = treatment: ctrl\n'
                     '^SAMPLE = GSM9\n!Sample_title = Biopsy 2\n!Sample_characteristics_ch1 = treatment: exp'),
            'GSE5': ('^SAMPLE = GSM6\n!Sample_title = Liver metastasis\n'
                     '!Sample_characteristics_ch1 = diagnosis: metastatic colorectal cancer\n'
                     '!Sample_library_strategy = RNA-Seq\n!Sample_library_source = transcriptomic'),
            'GSE7': ('^SAMPLE = GSM8\n!Sample_title = Tumor sample 1\n'
                     '!Sample_source_name_ch1 = HCT116\n'
                     '!Sample_library_source = transcriptomic single cell'),
        }
        # All fixture samples use the implemented reported strategy. The
        # existing assay classifier's title/design distinctions still apply.
        metadata_by_gse = {gse: '\n'.join(line + ('\n!Sample_library_strategy = RNA-Seq'
                            if line.startswith('^SAMPLE = ') else '') for line in text.splitlines())
                           for gse, text in metadata_by_gse.items()}
        accessions = ('GSE6', 'GSE1', 'GSE2', 'GSE3', 'GSE4', 'GSE5', 'GSE7')
        with TemporaryDirectory() as root:
            output = Path(root) / 'catalog.csv'
            command = ['fetch_geo_data.py', 'search', '--limit', '4', '--output', str(output)]
            with patch('sys.argv', command), patch.object(supp, 'check_rna_seq', return_value={'has_rna_seq_counts': True}), patch.object(geo, 'load_search_config', return_value=config), patch.object(
                geo, 'search_accessions', return_value=iter(accessions)
            ), patch.object(geo, 'fetch_geo_series', side_effect=series) as fetch_series, patch.object(
                geo, 'request_geo_text', side_effect=lambda gse, *_: metadata_by_gse[gse]
            ) as request_samples:
                self.assertEqual(geo.main(), 0)
            self.assertCountEqual([call.args[0] for call in fetch_series.call_args_list], accessions)
            self.assertCountEqual([call.args[:2] for call in request_samples.call_args_list],
                                  [(gse, 'gsm') for gse in metadata_by_gse])
            with output.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual([(row['gse'], row['seq_type'], row['contain_treatment'], row['contain_cell_lines'])
                                  for row in csv.DictReader(stream)], [
                    ('GSE3', geo.SINGLE_CELL_SEQ, 'True', 'False'), ('GSE4', geo.CATALOG_BULK_SEQ, 'True', 'False'),
                    ('GSE5', geo.CATALOG_BULK_SEQ, 'False', 'False'), ('GSE7', geo.SINGLE_CELL_SEQ, 'False', 'True'),
                ])

    def test_crc_screen_requires_focus_beyond_cell_line_origin(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling',
                  'search_terms': ['colorectal cancer', 'colorectal carcinoma', 'colon cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Human promoter directionality', 'geo_species': 'Homo sapiens',
               'geo_experiment_type': 'RNA profiling', 'geo_overall_design': 'HCT116 cells were profiled.'}
        cell_lines = {'GSM1': {'source_name_ch1': ['HCT116'], 'characteristics_ch1': [
            'cell line: HCT116, cell type: colorectal carcinoma',
        ]}, 'GSM2': {'source_name_ch1': ['HEK293T']}}

        for extra in ({}, {'title': 'Promoter profiling in colorectal cancer cell lines'},
                      {'title': 'Promoter profiling using colon cancer cells'},
                      {'geo_overall_design': 'HCT116 (colorectal cancer) was profiled.'}):
            with self.subTest(extra=extra):
                result = geo.screen_study({**row, **extra}, config, phrases, lambda: cell_lines,
                                          load_summary=lambda: 'Patients with colorectal cancer often receive chemotherapy. '
                                          'We mapped transcription.')
                self.assertEqual(result[:2], ('excluded', 'crc_cell_line_only'))

        for summary in (
            'We investigated the contribution of a transcription factor to colorectal cancer.',
            'This study investigates how colon cancer cells respond to genotoxic 5FU treatment.',
        ):
            with self.subTest(summary=summary):
                result = geo.screen_study(row, config, phrases, lambda: cell_lines, load_summary=lambda: summary)
                self.assertEqual(result[:2], ('eligible', 'series_summary_match'))

        biopsies = {**cell_lines, 'GSM3': {'title': ['Patient biopsy'],
                                         'characteristics_ch1': ['cell type: colorectal carcinoma cells']}}
        self.assertEqual(geo.screen_study(row, config, phrases, lambda: biopsies)[0], 'eligible')
        for title in ('Comparing oxaliplatin-resistant colorectal cancer cell lines',
                      'RNA-seq of colorectal cancer cell lines treated with oxaliplatin',
                      'Transcriptomic profiling of parental and radioresistant colorectal cancer cell lines'):
            with self.subTest(title=title):
                result = geo.screen_study({**row, 'title': title}, config, phrases, lambda: cell_lines)
                self.assertEqual(result[:2], ('eligible', 'series_title_match'))

    def test_crc_screen_recognizes_cell_line_comparisons_with_primary_tumors(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE90830', 'title': 'Expression profiling of cultured cells',
               'geo_species': 'Homo sapiens', 'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        samples = {'GSM1': {'title': ['HCT116'], 'characteristics_ch1': [
            'cell line: HCT116', 'cell type: colorectal cancer',
        ]}}
        cases = (
            ({'title': 'Integrative proteogenomic characterization of colorectal cancer cell lines and primary tumors'},
             '', 'series_title_match'),
            ({'title': 'Comparison of CRC cell lines and primary tumors'}, '', 'series_title_match'),
            ({'geo_overall_design': 'Comparison of primary tumour samples with paired colorectal cancer cell lines.'},
             '', 'sample_screen_passed'),
            ({}, 'Integrative analysis comparing colorectal cancer (CRC) cell lines to primary tumors.',
             'series_summary_match'),
            ({'title': 'An RNA-binding protein regulates oncogenic splicing in CRC'}, '', 'series_title_match'),
            ({'title': 'Role of mitochondrial signaling in colorectal tumor progression'}, '', 'series_title_match'),
            ({}, 'Our data identify a driver of gene expression in CRC.', 'series_summary_match'),
        )
        for fields, summary, reason in cases:
            with self.subTest(fields=fields, summary=summary):
                outcome = geo.screen_study({**row, **fields}, config, phrases, lambda: samples,
                                           load_summary=lambda: summary)
                self.assertEqual(outcome[:2], ('eligible', reason))

        mixed = {**samples, 'GSM2': {'characteristics_ch1': ['cancer type: lung']}}
        comparison, _, _ = cases[0]
        self.assertEqual(geo.screen_study({**row, **comparison}, config, phrases, lambda: mixed)[:3],
                         ('excluded', 'non_colorectal_cancer', 'GSM2'))

    def test_crc_screen_ignores_prior_lab_work_and_cell_line_source_labels(self):
        config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}
        phrases = geo.study_search_phrases(config)
        row = {'gse': 'GSE1', 'title': 'Sequencing workflow validation using colorectal cancer cell lines and primary tumors',
               'geo_species': 'Homo sapiens', 'geo_experiment_type': 'RNA profiling', 'geo_overall_design': ''}
        samples = {'GSM1': {'title': ['HCT116'], 'source_name_ch1': ['Colorectal cancer cell line']}}
        for design, summary in (
            ('', 'Prior studies reported a comparison of colorectal cancer cell lines and primary tumors. '
                 'We evaluated a sequencing workflow.'),
            ('RNA-seq of colorectal tumor cells HCT116.',
             'We evaluated a sequencing workflow using colorectal cancer cell lines.'),
        ):
            with self.subTest(design=design, summary=summary):
                result = geo.screen_study({**row, 'geo_overall_design': design}, config, phrases, lambda: samples,
                                          load_summary=lambda: summary)
                self.assertEqual(result[:2], ('excluded', 'crc_cell_line_only'))

    def test_treatment_classification_excludes_controls_and_library_preparation(self):
        for label in ('untreated', 'treated with PBS', 'DMSO vehicle', '0.1% DMSO', 'PRAISE', 'CMC+,RA3+,DA3+',
                      'fresh frozen', 'cultured in DMEM'):
            with self.subTest(label=label):
                self.assertFalse(geo.sample_has_treatment({'characteristics': f'treatment: {label}'}))
        self.assertTrue(geo.sample_has_treatment({'characteristics': 'cell line: RKO, treatment: irinotecan'}))
        self.assertTrue(geo.treatment_in_text('We treated HCT116 cells with 0.5 µM oxaliplatin.'))
        self.assertTrue(geo.treatment_in_text('RNA-seq of HCT116 cells with or without PHGDH knockout.'))
        self.assertFalse(geo.treatment_in_text('Patients received a histologically confirmed diagnosis.'))
        self.assertFalse(geo.treatment_in_text('No patients received neoadjuvant chemotherapy.'))
        self.assertFalse(geo.treatment_in_text('Extracted RNA was treated with bisulfite before sequencing.'))

    def test_treatment_field_compares_reported_groups_across_samples(self):
        for values, expected in (
            (('ctrl', 'exp'), True),
            (('2D', '3D'), True),
            (('ctrl', ' CTRL ', 'n/a', 'unknown', ''), False),
            (('untreated', 'PRAISE'), False),
            (('control', 'RNase R'), False),
            (('ctrl\ntreatment: exp',), False),
        ):
            with self.subTest(values=values):
                samples = [{'characteristics': f'Treatment: {value}'} for value in values]
                self.assertEqual(geo.samples_have_treatment(samples), expected)

    def test_search_treatment_backfill_uses_saved_samples_and_geo_summary(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            samples = Path(root) / 'samples.csv'
            catalog.write_text(
                'gse,title,geo_overall_design,seq_type\n'
                'GSE1,Tissue profiling,Patients received neoadjuvant chemotherapy.,rna_seq_bulk\n'
                'GSE2,Tissue profiling,Cell line profiling.,rna_seq_bulk\n'
                'GSE3,Tissue profiling,Cell line profiling.,rna_seq_bulk\n'
                'GSE4,Tissue profiling,Adjacent normal controls and tumor biopsies.,pseudouridine_seq\n'
                'GSE5,Tissue profiling,Colorectal tumor biopsies.,rna_seq_bulk\n',
                encoding='utf-8',
            )
            samples.write_text(
                'gsm,gse_ids,characteristics\n'
                'GSM1,GSE2,treatment: irinotecan\n'
                'GSM2,GSE4,treatment: PRAISE\n'
                'GSM3,GSE4; GSE5,"tissue: tumor, Treatment: ctrl"\n'
                'GSM4,GSE5,treatment: exp\n',
                encoding='utf-8',
            )
            fields, before = geo.read_catalog_rows(catalog)
            summaries = {'GSE3': 'Patients received a single dose of pembrolizumab.',
                         'GSE4': 'Cells were observed without treatment.'}
            command = ['fetch_geo_data.py', 'search', '--treatment-only', '--input', str(catalog),
                       '--sample-metadata', str(samples)]
            with patch('sys.argv', command), patch.object(geo, 'fetch_series_summaries',
                                                         return_value=summaries) as lookup:
                self.assertEqual(geo.main(), 0)
            self.assertEqual(set(lookup.call_args.args[0]), {'GSE3', 'GSE4'})
            new_fields, after = geo.read_catalog_rows(catalog)
            self.assertEqual(new_fields, [*fields, 'contain_treatment'])
            self.assertEqual([row.pop('contain_treatment') for row in after], ['True', 'True', 'True', 'False', 'True'])
            self.assertEqual(after, before)

    def test_cell_line_detection_uses_identity_and_ignores_mislabeled_tissue(self):
        for sample in (
            {'source_name': 'HCT-116'},
            {'characteristics': 'cell line: ABC123'},
            {'characteristics': 'cell type: immortalized epithelial cells'},
            {'biological_material': 'SW620'},
        ):
            with self.subTest(sample=sample):
                self.assertTrue(geo.sample_has_cell_line(sample))
        for sample in (
            {'source_name': 'Adjacent normal', 'characteristics': 'cell line: colorectum'},
            {'title': 'Patient 1 metastasis', 'characteristics': 'cell line: patient 1'},
            {'title': 'PDO MSK107Li cells', 'characteristics': 'cell line: MSK107Li'},
            {'title': 'Primary colon fibroblast culture', 'source_name': 'Colon'},
            {'title': 'Subcutaneous SW480 xenograft', 'source_name': 'Tumor tissue'},
        ):
            with self.subTest(sample=sample):
                self.assertFalse(geo.sample_has_cell_line(sample))
        self.assertFalse(geo.study_has_cell_lines(
            {'title': 'Analysis of patient tissue'},
            summary='We sequenced tumor biopsies. We validated the result in established cell lines.',
        ))
        self.assertTrue(geo.study_has_cell_lines({
            'title': 'Gene expression profiles of tumors, colorectal cell lines, and organoids',
        }))

    def test_search_cell_line_backfill_preserves_other_study_flags(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            samples = Path(root) / 'samples.csv'
            catalog.write_text(
                'gse,title,geo_overall_design,contain_treatment\n'
                'GSE1,Tissue profiling,Expression profiling.,True\n'
                'GSE2,Tissue profiling,Expression profiling.,False\n'
                'GSE3,Tissue profiling,Expression profiling.,True\n',
                encoding='utf-8',
            )
            samples.write_text(
                'gsm,gse_ids,source_name,characteristics\n'
                'GSM1,GSE1,RKO,cell line: RKO\n'
                'GSM2,GSE1,primary tumor,tissue: colon\n'
                'GSM3,GSE3,adjacent normal,cell line: colorectum\n',
                encoding='utf-8',
            )
            fields, before = geo.read_catalog_rows(catalog)
            summaries = {'GSE2': 'We performed RNA-seq on established cell lines.',
                         'GSE3': 'We sequenced patient biopsies.'}
            command = ['fetch_geo_data.py', 'search', '--cell-lines-only', '--input', str(catalog),
                       '--sample-metadata', str(samples)]
            with patch('sys.argv', command), patch.object(geo, 'fetch_series_summaries',
                                                         return_value=summaries) as lookup:
                self.assertEqual(geo.main(), 0)
            self.assertEqual(set(lookup.call_args.args[0]), {'GSE2', 'GSE3'})
            new_fields, after = geo.read_catalog_rows(catalog)
            self.assertEqual(new_fields, [*fields, 'contain_cell_lines'])
            self.assertEqual([row.pop('contain_cell_lines') for row in after], ['True', 'True', 'False'])
            self.assertEqual(after, before)

    def test_sample_types_distinguish_specimen_from_disease_and_model_origin(self):
        cases = (
            ({'source_name': 'Normal liver tissue', 'characteristics': 'diagnosis: metastatic colorectal cancer'},
             'normal_tissue'),
            ({'source_name': 'primary rectal tumor', 'characteristics': 'diagnosis: metastatic colorectal cancer'},
             'primary_tumor'),
            ({'source_name': 'Colon', 'characteristics': 'tissue: Primary CRC total RNA'}, 'primary_tumor'),
            ({'source_name': 'Liver', 'characteristics': 'sample type: metastasis'}, 'liver_metastasis'),
            ({'source_name': 'Liver'}, ''),
            ({'source_name': 'Tumor'}, 'tumor'),
            ({'title': 'Patient-derived organoid from liver metastasis'}, 'organoid'),
            ({'source_name': 'Colon', 'characteristics': 'disease state: Normal'}, 'normal_tissue'),
            ({'source_name': 'Healthy biopsy sample'}, 'healthy_normal'),
            ({'title': 'APC-mutant colonoid'}, 'organoid'),
            ({'title': 'HCT116 xenograft'}, 'xenograft'),
            ({'source_name': 'Colon', 'characteristics': 'cell line: HCA-7'}, 'cell_line'),
            ({'source_name': 'Colorectal cancer',
              'characteristics': 'disease state: primary colorectal cancer cell line'}, 'cell_line'),
            ({'source_name': 'Colon adenocarcinoma', 'characteristics': 'cell line: CSF-1R- TAMs'},
             'tumor'),
            ({'source_name': 'CRC_colonic mucosa',
              'characteristics': 'cell type: Human Intestinal Lymphatic Endothelial cells (HILEC)'},
             'endothelial_cells'),
            ({'source_name': 'Liver Sinusoidal Endothelial Cell (LSEC)',
              'characteristics': 'treatment: conditioned medium from SW620 cells'}, 'endothelial_cells'),
            ({'source_name': 'Primary dermal microvascular endothelial cells'}, 'endothelial_cells'),
            ({'source_name': 'Primary tumor', 'characteristics': 'cell type: epithelial cells, endothelial cells'},
             'primary_tumor'),
            ({'source_name': 'Primary tumor', 'characteristics': 'cell type: epithelial and endothelial cells'},
             'primary_tumor'),
        )
        for sample, expected in cases:
            with self.subTest(sample=sample):
                self.assertEqual(geo.sample_biological_type(sample), expected)

    def test_sample_type_backfill_keeps_all_distinct_groups_in_one_study(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            samples = Path(root) / 'samples.csv'
            catalog.write_text(
                'gse,title,contain_cell_lines,geo_overall_design\n'
                'GSE1,A mixed study,True,RNA was extracted from organoids.\n'
                'GSE2,Isolated endothelial cells,False,Endothelial cells were isolated from colorectal cancers. '
                'The cells were expanded for RNA sequencing.\n'
                'GSE3,Unspecified tissue,False,Cell isolation kits were compared.\n'
                'GSE4,No annotation,False,Cell isolation kits were compared.\n',
                encoding='utf-8',
            )
            samples.write_text(
                'gsm,gse_ids,source_name\n'
                'GSM1,GSE1,Liver metastasis\n'
                'GSM2,GSE1,Adjacent normal mucosa\n'
                'GSM3,GSE1,Primary colorectal tumor\n'
                'GSM4,GSE1,Liver metastasis\n'
                'GSM5,GSE2,Colonic mucosa\n'
                'GSM6,GSE3,Liver\n',
                encoding='utf-8',
            )
            fields, before = geo.read_catalog_rows(catalog)
            command = ['fetch_geo_data.py', 'search', '--sample-types-only', '--input', str(catalog),
                       '--sample-metadata', str(samples)]
            summaries = {
                'GSE3': 'In this study, we developed a colon-cancer-tissue system for single-cell sequencing.',
                'GSE4': 'Colorectal cancer remains common. Previously published tumor biopsies were profiled.',
            }
            with patch('sys.argv', command), patch.object(geo, 'fetch_series_summaries',
                                                         return_value=summaries) as lookup:
                self.assertEqual(geo.main(), 0)
            self.assertEqual(set(lookup.call_args.args[0]), {'GSE3', 'GSE4'})
            new_fields, after = geo.read_catalog_rows(catalog)
            self.assertEqual(new_fields, [*fields, 'sample_types'])
            self.assertEqual([r.pop('sample_types') for r in after], [
                'adjacent_normal; biospecimen; liver_metastasis', 'endothelial_cells', 'biospecimen', 'unknown',
            ])
            self.assertEqual(after, before)

    def test_sample_types_use_design_to_resolve_generic_tumor_annotation(self):
        row = {'geo_overall_design': 'Total RNA was extracted from patient-derived organoids.'}
        self.assertEqual(geo.catalog_sample_types(row, ('tumor',)), 'organoid')
        self.assertEqual(geo.catalog_sample_types(row, ('normal_tissue',)), 'normal_tissue')
        self.assertEqual(geo.catalog_sample_types(row, ('primary_tumor',)), 'biospecimen')
        summary = 'We sequenced primary colon tumors.'
        self.assertEqual(geo.catalog_sample_types(row, summary=summary), 'organoid')
        self.assertEqual(geo.catalog_sample_types(row, ('liver_metastasis',), summary=summary), 'liver_metastasis')
        self.assertEqual(geo.catalog_sample_types({
            'geo_overall_design': 'Gene expression of primary CRC samples was profiled.',
        }), 'biospecimen')

    def test_sample_type_fallbacks_use_specimen_labels_instead_of_donor_diagnosis(self):
        cases = (
            ([{'source_name': 'Ileum', 'characteristics': 'disease state: Colon cancer'}],
             '', '', 'intestinal_tissue'),
            ([{'source_name': 'Liver'}, {'source_name': 'Colon'}],
             'Tissue sections from pre- and post-progression biopsies were analyzed.', '', 'biospecimen'),
            ([{'source_name': 'Colon', 'characteristics': 'sample: metastasis sample'},
              {'source_name': 'Colon', 'characteristics': 'sample: tumor sample'}],
             '', '', 'biospecimen; metastasis_unspecified'),
            ([{'source_name': 'HT-29', 'characteristics': 'origin: Xenograft'}],
             '', '', 'xenograft'),
            ([{'source_name': 'Patient 1', 'characteristics': 't cell clone: DP8a clone A10'}],
             'Gene expression of clones derived from the blood and colon.', '', 'immune_cells'),
            ([{'source_name': 'Colon'}], '', 'Normal colorectal biopsies from adults were analyzed.', 'normal_tissue'),
            ([{'source_name': 'HUVEC'}], 'RNA was extracted from co-cultured HUVECs and RKO cells.',
             '', 'endothelial_cells'),
        )
        for samples, design, summary, expected in cases:
            with self.subTest(expected=expected, samples=samples):
                types = geo.sample_labels_for_study(samples)
                self.assertEqual(geo.catalog_sample_types(
                    {'geo_overall_design': design}, types, summary=summary, samples=samples), expected)

    def test_study_merge_normalizes_legacy_biospecimen_labels(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            catalog.write_text(
                'gse,sample_types\nGSE1,primary_tumor; liver_metastasis; tumor; cell_line\n',
                encoding='utf-8',
            )
            row = {'gse': 'GSE2', 'geo_species': 'Homo sapiens', 'sample_types': 'organoid'}
            self.assertTrue(geo.save_results(catalog, [row], merge=True))
            _, studies = geo.read_catalog_rows(catalog)
            self.assertEqual([study['sample_types'] for study in studies], [
                'biospecimen; liver_metastasis; cell_line', 'organoid',
            ])

    def test_sample_type_backfill_reads_culture_protocols_before_summary(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            samples = Path(root) / 'samples.csv'
            catalog.write_text(
                'gse,title,geo_overall_design\n'
                'GSE1,A colon cancer study,Human colorectal cancer cells were cultured for RNA sequencing.\n',
                encoding='utf-8',
            )
            samples.write_text('gsm,gse_ids,source_name\nGSM1,GSE1,Colon\n', encoding='utf-8')
            soft = (
                '^SAMPLE = GSM1\n'
                '!Sample_title = Sample 1\n'
                '!Sample_treatment_protocol_ch1 = HCT116 cells were treated and profiled.\n'
            )
            with patch.object(geo, 'request_geo_text', return_value=soft) as request, \
                    patch.object(geo, 'fetch_series_summaries') as lookup:
                self.assertEqual(geo.backfill_study_sample_types(catalog, catalog, sample_csv=samples), 0)
            self.assertEqual(request.call_args.args[:2], ('GSE1', 'gsm'))
            lookup.assert_not_called()
            self.assertEqual(geo.read_catalog_rows(catalog)[1][0]['sample_types'], 'cell_line')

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
            dict(base, gse='GSE7', title='Colorectal cancer and inflammatory disease'),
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
                'GSM1,"[""GSE1""]",Normal colon control,,,\n'
                'GSM2,"[""GSE2""]",Biopsy,,diagnosis: Breast cancer,\n'
                'GSM5,"[""GSE5""]",Tumor sample 1,,,\n'
                'GSM7,"[""GSE7""]",Biopsy,,clinical condition: Crohn disease,\n', encoding='utf-8-sig',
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
                ('GSE7', 'excluded', 'non_crc_disease_cohort', 'GSM7'),
            ])
            self.assertIn('breast cancer', rows[0]['detail'])
            with self.assertRaises(FileExistsError):
                geo.audit_catalog(catalog, samples, config, catalog)
            self.assertEqual((catalog.read_bytes(), samples.read_bytes()), originals)


class AccessionAuditTests(unittest.TestCase):
    config = {'species': 'Homo sapiens', 'assay': 'RNA profiling', 'search_terms': ['colorectal cancer']}

    def test_accession_audit_checks_evidence_in_order_and_flags_cohorts(self):
        cases = (
            ('Colorectal cancer expression', 'Colon tumors were sequenced',
             'We analyzed colorectal tumors.', 'title', 'CRC-related'),
            ('GRHL2-mediated ferroptosis in colorectal cancer cells', '', '',
             'title', 'CRC-related'),
            ('Profiling in HCT116 cells', 'We sequenced colorectal tumors',
             'We analyzed colorectal tumors.', 'overall_design', 'CRC-related'),
            ('Expression profiles', 'Tumor RNA was sequenced',
             'We analyzed colorectal tumors.', 'sample', 'CRC-related'),
            ('Expression profiles', 'Tumor RNA was sequenced',
             'We analyzed colorectal tumors.', 'summary', 'CRC-related'),
            ('Transcriptome analysis', '', 'We analyzed previously published data from colorectal tumors.',
             'summary', 'CRC-related'),
            ('Profiling in HCT116 cells', 'The cells were sequenced',
             'Previous studies reported this in colorectal cancer. We analyzed breast tumors.',
             '', 'no CRC evidence found'),
            ('RNA profiles', '',
             'Another research group sequenced colon cancer cells.We studied gastric cancer cells.',
             '', 'no CRC evidence found'),
            ('Neuroblastoma regulation', '',
             'We found that a CRC module includes several transcription factors.',
             '', 'no CRC evidence found'),
        )
        phrase = geo.accession_audit_phrase(self.config)
        normal = {'title': ['Healthy normal colon control'], 'characteristics_ch1': ['disease: healthy']}
        other_cancer = {'title': ['Matched normal tissue'], 'characteristics_ch1': ['cancer type: breast']}
        for title, design, summary, field, status in cases:
            with self.subTest(title=title, field=field, summary=summary):
                series = {'title': title, 'overall_design': design, 'summary': summary,
                          'type': ['Expression profiling by array'], 'sample_organism': ['Mus musculus'],
                          'sample_id': ['GSM1', 'GSM2']}
                sample = {'title': ['Colorectal cancer biopsy']} if field == 'sample' else normal
                result = geo.accession_audit_result(
                    'GSE1', series, self.config, phrase, lambda: {'GSM1': sample, 'GSM2': other_cancer}
                )
                self.assertEqual((result['evidence_field'], result['crc_status']), (field, status))
                self.assertEqual(result['assay_flag'], 'mismatch')
                self.assertEqual(result['species_flag'], 'mismatch')
                self.assertEqual(result['cohort_gsm'], 'GSM2')
                self.assertEqual(result['cohort_flags'], 'non_colorectal_cancer')
                self.assertEqual(result['evidence_gsm'], 'GSM1' if field == 'sample' else '')

    def test_accession_audit_keeps_crc_evidence_when_cohort_lookup_fails(self):
        series = {'title': 'Colorectal cancer RNA profiles', 'summary': '', 'overall_design': '',
                  'type': ['RNA profiling'], 'sample_id': ['GSM1']}
        with patch.object(geo, 'other_cancer_label') as check:
            result = geo.accession_audit_result('GSE1', series, self.config,
                                                geo.accession_audit_phrase(self.config), lambda: {})
        check.assert_not_called()
        self.assertEqual((result['crc_status'], result['cohort_status']), ('CRC-related', 'unverified'))
        self.assertIn('0 of 1', result['lookup_error'])

    def test_audit_snapshot_checks_current_text_and_gsm_membership(self):
        with closing(sqlite3.connect(':memory:')) as db:
            db.executescript(
                "CREATE TABLE gse (gse, title, overall_design, summary, type);"
                "CREATE TABLE gsm (gsm, title, source_name_ch1, source_name_ch2, characteristics_ch1,"
                " characteristics_ch2, organism_ch1, organism_ch2);"
                "CREATE TABLE gse_gsm (gse, gsm);"
                "INSERT INTO gse VALUES ('GSE1', 'CRC profiles', 'Design.', 'Background. ; ; Results.', 'RNA profiling');"
                "INSERT INTO gsm VALUES ('GSM1', 'CRC tumor', NULL, NULL, 'diagnosis: CRC', NULL, 'Homo sapiens', NULL);"
                "INSERT INTO gse_gsm VALUES ('GSE1', 'GSM1');"
            )
            current = dict(title='CRC profiles', summary='Background. Results.', gdstype='RNA profiling',
                           n_samples=1, samples=[{'accession': 'GSM1'}])
            with patch.object(geo, 'geo_accession_summaries', return_value={'GSE1': current}):
                verified, _ = geo.snapshot_audit_batch(db, ['GSE1'], lambda: None)
                self.assertEqual(verified['GSE1'][0]['summary'], 'Background. Results.')
                self.assertEqual(set(verified['GSE1'][1]), {'GSM1'})
                current['samples'] = [{'accession': 'GSM2'}]
                verified, archived_samples = geo.snapshot_audit_batch(db, ['GSE1'], lambda: None)
                self.assertEqual(verified, {})
                self.assertIn('GSM1', archived_samples['GSE1'])

    def test_accession_audit_reports_lookup_failure_and_resumes_from_checkpoint(self):
        series = (
            '^SERIES = GSE1\n!Series_title = Colorectal cancer\n!Series_sample_id = GSM1\n'
            '!Series_sample_organism = Homo sapiens\n!Series_type = RNA profiling\n'
        )
        with TemporaryDirectory() as root:
            accession_file = Path(root) / 'gse.txt'
            accession_file.write_text('GSE1\nGSE2\nGSE1\n', encoding='utf-8')
            output = Path(root) / 'audit.csv'
            command = ['fetch_geo_data.py', 'search', '--audit', '--accession-file', str(accession_file),
                       '--output', str(output)]
            def fetch(gse, **_):
                if gse == 'GSE1':
                    return series
                raise ValueError('GEO did not return the requested series')

            with patch('sys.argv', command), patch.object(geo, 'load_search_config', return_value=self.config), patch.object(
                geo, 'fetch_geo_series', side_effect=fetch
            ) as fetch_series, patch.object(
                geo, 'request_geo_text', return_value='^SAMPLE = GSM1\n!Sample_title = Healthy control\n'
            ):
                self.assertEqual(geo.main(), 0)
                self.assertCountEqual([call.args[0] for call in fetch_series.call_args_list], ['GSE1', 'GSE2'])
                _, results = geo.read_catalog_rows(output)
                self.assertEqual([r['gse'] for r in results], ['GSE1', 'GSE2'])
                self.assertEqual([r['crc_status'] for r in results], ['CRC-related', 'unverified'])
                self.assertEqual(results[0]['cohort_status'], 'no other cohort found')
                self.assertIn('Series lookup', results[1]['lookup_error'])
                original = output.read_bytes()
                output.unlink()
                fetch_series.reset_mock()
                self.assertEqual(geo.main(), 0)
                fetch_series.assert_not_called()
                self.assertEqual(output.read_bytes(), original)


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
        self.assertEqual(geo.classify_seq_type(row, 'Cellular barcoding was used to track tumor lineages.'),
                         geo.BULK_SEQ)
        self.assertEqual(geo.classify_seq_type(row, designs=['Polysome profiling of tumor cells.']), geo.BULK_SEQ)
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
        geo.label_seq_types(rows, {}, {'GSE1': ('Single-cell RNA-seq of matched tissue.', '')}, selected={'GSM2'})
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
            fields, _ = geo.read_sample_export(output)
            self.assertNotIn('seq_type', fields)
            backfill = ['fetch_geo_data.py', 'samples', '--seq-type-only', '--output', str(output)]
            with patch('sys.argv', backfill), patch.object(geo, 'request_geo_text') as request:
                self.assertEqual(geo.main(), 0)
            request.assert_not_called()
            with output.open(encoding='utf-8-sig', newline='') as stream:
                self.assertEqual({row['gsm']: row['seq_type'] for row in csv.DictReader(stream)},
                                 {'GSM1': geo.SINGLE_CELL_SEQ, 'GSM2': geo.UNKNOWN_SEQ})

    def test_study_backfill_reads_title_and_design_without_requesting_geo(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            catalog.write_text(
                'gse,title,geo_overall_design,note\n'
                'GSE1,Single-cell RNA-seq of matched tissue,RNA-seq of matched tissue,first\n'
                'GSE2,Profiling matched samples,Organoids were grown from single cells and processed for bulk RNA-seq.,second\n'
                'GSE3,Single-cell RNA-seq of matched tissue,Bulk RNA-seq of matched tumors,third\n'
                'GSE4,Transcriptomic profiling,RNA-sequencing of pooled RNA,fourth\n'
                'GSE5,RNA sequencing of biopsies,Processed with Cell Ranger,fifth\n'
                'GSE6,RNA sequencing and ribosome profiling of cells,Treated and control cells,sixth\n'
                'GSE7,Profiling matched samples,Previously published RNA-seq of matched tumors,seventh\n'
                'GSE8,RNA binding study,HITS-CLIP-seq profiling of IGF2BP3,eighth\n'
                'GSE9,Translation study,RiboSeq was performed on HCT116 cells,ninth\n'
                'GSE10,Profiling matched samples,Spatial RNA-seq using Visium,tenth\n'
                'GSE11,A single-nucleus RNA-seq atlas,Processed using 3 prime snRNA-seq,eleventh\n'
                'GSE12,Post-transcriptional regulation,MicroRNA sequencing was performed,twelfth\n'
                'GSE13,Profiling matched samples,Previously published HITS-CLIP-seq,thirteenth\n'
                'GSE14,Translation study,Ribo-seq and total cytoplasmic RNA (Total RNA) sequencing,fourteenth\n'
                'GSE15,Translation study,Ribosome profiling and mRNA sequencing of HCT116 cells,fifteenth\n'
                'GSE16,Expression profiling,Bulk RNA-seq of tumors,sixteenth\n'
                'GSE17,RNA-sequencing of tumors,Gene expression of tumors,seventeenth\n'
                'GSE18,Expression profiling,Gene expression of matched tumors,eighteenth\n'
                'GSE19,Expression profiling [mRNA],Gene expression of matched tumors,nineteenth\n',
                encoding='utf-8',
            )
            fields, original = geo.read_catalog_rows(catalog)
            command = ['fetch_geo_data.py', 'search', '--seq-type-only', '--input', str(catalog)]
            summaries = {
                'GSE16': 'We performed HITS-CLIP-seq to identify RNA targets.',
                'GSE17': 'We performed single-cell RNA sequencing of tumors.',
                'GSE18': 'We performed HITS-CLIP-seq to identify RNA targets.',
            }
            with patch('sys.argv', command), patch.object(geo, 'fetch_series_summaries',
                                                         return_value=summaries) as lookup:
                self.assertEqual(geo.main(), 0)
            lookup.assert_called_once()
            self.assertEqual(set(lookup.call_args.args[0]), {'GSE5', 'GSE7', 'GSE13', 'GSE17', 'GSE18'})
            self.assertEqual(
                geo.catalog_seq_type({'title': 'Bulk RNA-seq of tumors'}, summary='Single-cell RNA-seq of tumors'),
                geo.CATALOG_BULK_SEQ,
            )
            saved_fields, saved = geo.read_catalog_rows(catalog)
            self.assertEqual(saved_fields, [*fields, 'seq_type'])
            self.assertEqual([row.pop('seq_type') for row in saved], [
                geo.SINGLE_CELL_SEQ, geo.CATALOG_BULK_SEQ, geo.SINGLE_CELL_SEQ, geo.CATALOG_BULK_SEQ,
                geo.UNKNOWN_SEQ, 'rna_seq_bulk; ribo_seq', geo.UNKNOWN_SEQ,
                'hits_clip_seq', geo.RIBO_SEQ, 'spatial_transcriptomics', 'single_nucleus_rna_seq',
                'mirna_seq', geo.UNKNOWN_SEQ, 'rna_seq_bulk; ribo_seq', 'rna_seq_bulk; ribo_seq',
                geo.CATALOG_BULK_SEQ, geo.SINGLE_CELL_SEQ, 'hits_clip_seq', geo.CATALOG_BULK_SEQ,
            ])
            self.assertEqual(saved, original)

    def test_study_backfill_uses_sample_counts_before_requesting_summary(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            samples = Path(root) / 'samples.csv'
            catalog.write_text(
                'gse,title,sample_count,geo_overall_design\n'
                'GSE1,Tumor expression profiling,1,\n'
                'GSE2,Tumor expression profiling,2,\n'
                'GSE3,Tumor expression profiling,1,\n'
                'GSE4,Tumor expression profiling,1,\n'
                'GSE5,Tumor expression profiling,1,\n'
                'GSE6,Tumor expression profiling,1,\n',
                encoding='utf-8',
            )
            samples.write_text(
                'gsm,gse_ids,library_strategy,library_source,data_processing\n'
                'GSM1,GSE1,RNA-Seq,transcriptomic,HTSeq produced gene counts for each sample.\n'
                'GSM2,GSE2,RNA-Seq,transcriptomic,HTSeq produced gene counts for each sample.\n'
                'GSM3,GSE3,RNA-Seq,transcriptomic,Cell Ranger produced per-cell counts.\n'
                'GSM4,GSE4,RNA-Seq,other,FeatureCounts produced read counts for protein-coding genes in all samples.\n'
                'GSM5,GSE5,RNA-Seq,other,FeatureCounts produced gene counts for each sample. Cell Ranger processed cells.\n'
                'GSM6,GSE6,RNA-Seq,other,Reads were aligned to the reference genome.\n',
                encoding='utf-8',
            )
            summaries = dict.fromkeys(('GSE2', 'GSE3', 'GSE5'), 'We performed single-cell RNA-seq.')
            with patch.object(geo, 'fetch_series_summaries', return_value=summaries) as lookup:
                self.assertEqual(geo.backfill_study_seq_types(catalog, catalog, sample_csv=samples), 0)
            lookup.assert_called_once_with({'GSE2', 'GSE3', 'GSE5', 'GSE6'})
            _, saved = geo.read_catalog_rows(catalog)
            self.assertEqual([row['seq_type'] for row in saved], [
                geo.CATALOG_BULK_SEQ, geo.SINGLE_CELL_SEQ, geo.SINGLE_CELL_SEQ,
                geo.CATALOG_BULK_SEQ, geo.SINGLE_CELL_SEQ, geo.UNKNOWN_SEQ,
            ])

    def test_series_summary_lookup_matches_accessions_and_checks_missing_records(self):
        indexed = {'result': {'uids': ['200000001'], '200000001': {
            'accession': 'GSE1', 'summary': 'RNA expression in colon cancer',
        }}}
        with patch.object(geo, 'entrez_json', return_value=indexed) as batch, patch.object(
            geo, 'fetch_geo_series', return_value='!Series_summary = Single-cell RNA-seq of tumors'
        ) as fallback:
            self.assertEqual(geo.fetch_series_summaries({'GSE1', 'GSE2'}), {
                'GSE1': 'RNA expression in colon cancer', 'GSE2': 'Single-cell RNA-seq of tumors',
            })
        self.assertEqual(batch.call_args.kwargs['id'], '200000001,200000002')
        self.assertEqual(fallback.call_args.args, ('GSE2',))

    def test_ncounter_study_typing_uses_summary_and_saved_sample_metadata(self):
        series = ('!Series_title = Targeted gene expression profiling\n'
                  '!Series_summary = Expression measured using the NanoString nCounter panel')
        self.assertEqual(geo.study_row('GSE1', series)['seq_type'], geo.NCOUNTER_SEQ)
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            catalog.write_text(
                'gse,title,geo_overall_design\n'
                'GSE1,Targeted gene expression profiling,Samples from matched tissue\n'
                'GSE2,RNA-seq of matched tissue,nCounter analysis of companion samples\n'
                'GSE3,NanoString CosMx profiling,Spatial transcriptomics of matched tissue\n'
                'GSE4,Targeted gene expression profiling,Samples from matched tissue\n',
                encoding='utf-8',
            )
            samples = Path(root) / 'samples.csv'
            samples.write_text(
                'gsm,gse_ids,library_strategy,description\n'
                'GSM1,"[""GSE1""]",,NanoString nCounter panel\n'
                'GSM2,"[""GSE2""]",RNA-Seq,NanoString nCounter panel used in companion study\n'
                'GSM3,"[""GSE3""]",OTHER,NanoString CosMx spatial profiling\n'
                'GSM4,"[""GSE4""]",,NanoString nCounter panel\n'
                'GSM5,"[""GSE4""]",RNA-Seq,RNA-seq sample\n',
                encoding='utf-8',
            )
            command = ['fetch_geo_data.py', 'search', '--seq-type-only', '--input', str(catalog),
                       '--sample-metadata', str(samples)]
            with patch('sys.argv', command), patch.object(geo, 'fetch_series_summaries', return_value={}):
                self.assertEqual(geo.main(), 0)
            _, rows = geo.read_catalog_rows(catalog)
            self.assertEqual([row['seq_type'] for row in rows], [
                geo.NCOUNTER_SEQ, geo.CATALOG_BULK_SEQ, 'spatial_transcriptomics', geo.UNKNOWN_SEQ,
            ])

    def test_study_library_typing_requires_agreement_and_respects_named_assays(self):
        with TemporaryDirectory() as root:
            catalog = Path(root) / 'catalog.csv'
            catalog.write_text(
                'gse,title,geo_overall_design,geo_summary\n'
                'GSE1,Expression profiling,Treated and control tissues,Tissue profiling\n'
                'GSE2,Expression profiling,Treated and control tissues,Tissue profiling\n'
                'GSE3,Expression profiling,Bulk and single-cell RNA sequencing,Tissue profiling\n'
                'GSE4,Expression profiling,Treated and control tissues,Single-cell RNA-seq\n'
                'GSE5,Expression profiling,STAP-seq of cultured cells,Tissue profiling\n'
                'GSE6,Expression profiling,CAGE library construction,Tissue profiling\n'
                'GSE7,Expression profiling,Treated and control tissues,Tissue profiling\n'
                'GSE8,Expression profiling,Chromium Flex assay,Spatial transcriptomics of companion samples\n'
                'GSE9,Single-nucleus RNA-seq of tissues,Tissue profiling,Tissue profiling\n',
                encoding='utf-8',
            )
            samples = Path(root) / 'samples.csv'
            samples.write_text(
                'gsm,gse_ids,library_strategy,library_source\n'
                'GSM1,"[""GSE1""]",RNA-Seq,transcriptomic\n'
                'GSM2,"[""GSE1""]",RNA-Seq,Transcriptomic\n'
                'GSM3,"[""GSE2""]",RNA-Seq,transcriptomic\n'
                'GSM4,"[""GSE2""]",RNA-Seq,transcriptomic single cell\n'
                'GSM5,"[""GSE3""]",RNA-Seq,transcriptomic\n'
                'GSM6,"[""GSE4""]",RNA-Seq,transcriptomic\n'
                'GSM7,"[""GSE5""]",RNA-Seq,transcriptomic\n'
                'GSM8,"[""GSE6""]",RNA-Seq,transcriptomic\n'
                'GSM9,"[""GSE7""]",,Transcriptomic Single Cell\n'
                'GSM10,"[""GSE8""]",RNA-Seq,transcriptomic single cell\n'
                'GSM11,"[""GSE9""]",RNA-Seq,transcriptomic single cell\n',
                encoding='utf-8',
            )
            with patch.object(geo, 'fetch_series_summaries') as lookup:
                self.assertEqual(geo.backfill_study_seq_types(catalog, catalog, sample_csv=samples), 0)
            lookup.assert_not_called()
            _, rows = geo.read_catalog_rows(catalog)
            self.assertEqual([row['seq_type'] for row in rows], [
                geo.CATALOG_BULK_SEQ, geo.UNKNOWN_SEQ, geo.UNKNOWN_SEQ, geo.SINGLE_CELL_SEQ, 'stap_seq',
                'CAGE',
                geo.SINGLE_CELL_SEQ, geo.SINGLE_CELL_SEQ, geo.SINGLE_NUCLEUS_SEQ,
            ])

    def test_catalog_keeps_explicit_bulk_label_with_generic_rna_seq_mention(self):
        row = {
            'title': 'Expression profiling of cultured cells',
            'geo_overall_design': ('We performed bulk RNA-seq under four conditions. '
                                   'RNA-seq data were compared across conditions.'),
        }
        self.assertEqual(geo.catalog_seq_type(row, summary=None), geo.CATALOG_BULK_SEQ)

        row['geo_overall_design'] += ' We also performed single-cell RNA-seq.'
        self.assertEqual(geo.catalog_seq_type(row, summary=None), geo.UNKNOWN_SEQ)

    def test_catalog_distinguishes_per_cell_line_and_culture_from_per_cell(self):
        for design in (
            'We harvested tumors from 3 mice per cell line for RNA-Seq analysis.',
            'RNA-Seq yielded 50 M reads per cell culture sample library.',
        ):
            with self.subTest(design=design):
                row = {'title': 'Transcriptome profiling', 'geo_overall_design': design}
                self.assertEqual(
                    geo.catalog_seq_type(row, sample_seq_type=geo.CATALOG_BULK_SEQ), geo.CATALOG_BULK_SEQ,
                )

                row['geo_overall_design'] += ' Read counts were reported per cell.'
                self.assertEqual(
                    geo.catalog_seq_type(row, sample_seq_type=geo.CATALOG_BULK_SEQ), geo.UNKNOWN_SEQ,
                )

    def test_catalog_uses_rna_seq_libraries_to_resolve_single_cell_sequencing(self):
        sample_type = geo.sample_catalog_seq_type({'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'})
        for row, summary in (
            ({'title': 'Single-cell sequencing of tumor biopsies'}, ''),
            ({'title': 'Expression profiling'}, 'We performed single cell sequencing on tumor biopsies.'),
            ({'title': 'Expression profiling', 'geo_overall_design': 'Biopsies were collected for single cell sequencing.'}, ''),
        ):
            with self.subTest(row=row, summary=summary):
                self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.UNKNOWN_SEQ)
                self.assertEqual(
                    geo.catalog_seq_type(row, summary=summary, sample_seq_type=sample_type), geo.SINGLE_CELL_SEQ,
                )

    def test_catalog_distinguishes_sample_preparation_from_single_cell_sequencing(self):
        for design in (
            'Each tissue was dissociated to obtain a single cell suspension.',
            'RNA was extracted from each single-cell suspension.',
            'The cultures included pooled cells and single cell clones.',
            'RNA was extracted from each single-cell clone.',
        ):
            with self.subTest(design=design):
                row = {'title': 'Expression profiling of tumor tissue', 'geo_overall_design': design}
                self.assertEqual(
                    geo.catalog_seq_type(row, sample_seq_type=geo.CATALOG_BULK_SEQ), geo.CATALOG_BULK_SEQ,
                )
                row['geo_overall_design'] += ' We performed single-cell RNA sequencing.'
                self.assertEqual(
                    geo.catalog_seq_type(row, sample_seq_type=geo.CATALOG_BULK_SEQ), geo.SINGLE_CELL_SEQ,
                )

    def test_catalog_cellular_barcoding_alone_allows_sample_bulk_evidence(self):
        row = {'title': 'Expression profiling of tumors', 'geo_overall_design': 'mRNA profiles of tumor samples'}
        summary = 'We used cellular barcoding to track tumor lineages.'
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.UNKNOWN_SEQ)
        self.assertEqual(
            geo.catalog_seq_type(row, summary=summary, sample_seq_type=geo.CATALOG_BULK_SEQ),
            geo.CATALOG_BULK_SEQ,
        )
        self.assertEqual(
            geo.catalog_seq_type(row, summary=summary + ' Cell Ranger generated a gene-by-cell matrix.',
                                 sample_seq_type=geo.CATALOG_BULK_SEQ),
            geo.UNKNOWN_SEQ,
        )

    def test_catalog_ignores_public_data_references_sentence_by_sentence(self):
        row = {'title': 'Expression profiling of colon cancer cells'}
        reference = 'We compared survival using publicly available single-cell RNA-seq data.'

        self.assertEqual(geo.catalog_seq_type(row, summary=reference), geo.UNKNOWN_SEQ)
        self.assertEqual(
            geo.catalog_seq_type(row, summary=reference + ' We performed RNA-seq on modified cell lines.'),
            geo.CATALOG_BULK_SEQ,
        )
        self.assertEqual(
            geo.catalog_seq_type(row, summary='We performed TT-seq. ' + reference),
            'tt_seq',
        )
        self.assertEqual(
            geo.catalog_seq_type({**row, 'geo_overall_design': reference + ' We performed RNA-seq on cell lines.'}),
            geo.CATALOG_BULK_SEQ,
        )

    def test_catalog_ignores_other_series_assays_in_summary(self):
        row = {'gse': 'GSE1', 'title': 'Expression profiling of colon cancer cells'}
        for summary in (
            'We performed RNA-seq using an external ATAC-seq dataset for comparison.',
            'We performed RNA-seq and compared the results with Ribo-seq data from GSE2.',
            'We performed RNA-seq. The companion study used GRO-seq.',
            'We performed RNA-seq. ChIP-seq data are available under GSE2.',
            'RNA-seq data for this series are available under GSE1.',
            'We generated bulk RNA-seq and analyzed single-cell RNA-seq from other cohorts.',
        ):
            with self.subTest(summary=summary):
                self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.CATALOG_BULK_SEQ)

    def test_catalog_uses_deposited_bulk_cohort_in_a_broader_rna_seq_analysis(self):
        row = {'title': 'Transcriptomic profiling of primary and metastatic tumors'}
        summary = ('We analyzed cohorts across multiple cancer types, studying single-cell and bulk RNA-seq data. '
                   'We reproduced our findings using new, unpublished RNA-seq data from paired tumors.')
        sample_type = geo.sample_catalog_seq_type({'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'})
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.UNKNOWN_SEQ)
        self.assertEqual(
            geo.catalog_seq_type(row, summary=summary, sample_seq_type=sample_type), geo.CATALOG_BULK_SEQ,
        )

        mixed_summary = 'We profiled the same tumors using single-cell and bulk RNA-seq.'
        self.assertEqual(geo.catalog_seq_type(row, summary=mixed_summary, sample_seq_type=sample_type), geo.UNKNOWN_SEQ)

    def test_catalog_uses_series_evidence_when_summary_mentions_methylation(self):
        row = {
            'title': 'RNA sequencing of tumor samples',
            'geo_experiment_type': 'Expression profiling by high throughput sequencing',
        }
        summary = 'Results from RNA sequencing and whole-genome bisulfite sequencing were analyzed.'
        sample_type = geo.sample_catalog_seq_type({'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'})
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.UNKNOWN_SEQ)
        self.assertEqual(geo.catalog_seq_type(row, summary=summary, sample_seq_type=sample_type), geo.CATALOG_BULK_SEQ)

        row['geo_experiment_type'] += '; Methylation profiling by high throughput sequencing'
        self.assertEqual(geo.catalog_seq_type(row, summary=summary, sample_seq_type=sample_type), geo.UNKNOWN_SEQ)

    def test_catalog_ignores_whole_genome_sequencing_in_a_related_bioproject(self):
        row = {'title': 'Expression profiling of colon cancer cells'}
        sample_type = geo.sample_catalog_seq_type({'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'})
        for design in (
            'We studied drug resistance.\nPRJNA738674 contains related data with whole genome sequencing of cell lines.',
            'Whole-genome sequencing data are available in a separate BioProject PRJEB123.',
        ):
            with self.subTest(design=design):
                self.assertEqual(
                    geo.catalog_seq_type({**row, 'geo_overall_design': design}, sample_seq_type=sample_type),
                    geo.CATALOG_BULK_SEQ,
                )

        row['geo_overall_design'] = 'We performed whole genome sequencing and deposited the data under PRJNA738674.'
        self.assertEqual(geo.catalog_seq_type(row, sample_seq_type=sample_type), geo.UNKNOWN_SEQ)

    def test_catalog_distinguishes_single_cell_deconvolution_from_sequencing(self):
        row = {'title': 'Single-cell deconvolution of colon organoids'}
        sample_type = geo.sample_catalog_seq_type({'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'})
        self.assertEqual(geo.catalog_seq_type(row, sample_seq_type=sample_type), geo.CATALOG_BULK_SEQ)
        self.assertEqual(
            geo.catalog_seq_type(
                row, summary='We deconvolved bulk RNA-seq using an external single-cell RNA-seq reference dataset.',
            ),
            geo.CATALOG_BULK_SEQ,
        )
        self.assertEqual(
            geo.catalog_seq_type(row, summary='We generated single-cell RNA-seq data from the organoids.'),
            geo.SINGLE_CELL_SEQ,
        )

    def test_catalog_polysome_profiling_allows_transcriptomic_rna_seq_libraries(self):
        row = {'title': 'Study of translation in colon cancer cells'}
        summary = 'We performed polysome profiling. Total and polysomal RNA were measured by RNA sequencing.'
        sample_type = geo.sample_catalog_seq_type({'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic'})

        self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.UNKNOWN_SEQ)
        self.assertEqual(geo.catalog_seq_type(row, summary=summary, sample_seq_type=sample_type), geo.CATALOG_BULK_SEQ)
        self.assertEqual(
            geo.catalog_seq_type(row, summary='We performed polysome profiling.', sample_seq_type=sample_type),
            geo.CATALOG_BULK_SEQ,
        )
        self.assertEqual(
            geo.catalog_seq_type({**row, 'title': 'Study of translation [Ribo-seq]'},
                                 summary=summary, sample_seq_type=sample_type),
            geo.RIBO_SEQ,
        )

    def test_cage_library_selection_takes_precedence_over_generic_rna_seq(self):
        sample = {'library_strategy': 'RNA-Seq', 'library_source': 'transcriptomic', 'library_selection': 'CAGE'}
        self.assertEqual(geo.sample_catalog_seq_type(sample), 'CAGE')
        row = {'title': 'Expression profiling [RNA-seq]', 'geo_overall_design': 'RNA-seq of cultured cells'}
        self.assertEqual(geo.catalog_seq_type(row, sample_seq_type='CAGE'), 'CAGE')
        row = {'title': 'Expression profiling', 'geo_overall_design': 'Samples collected after cage changes'}
        self.assertEqual(geo.catalog_seq_type(row, sample_seq_type=geo.CATALOG_BULK_SEQ), geo.CATALOG_BULK_SEQ)

    def test_catalog_uses_specific_library_strategies_as_fallback(self):
        for strategy, expected in (
            ('miRNA-Seq', 'mirna_seq'), ('ncRNA-Seq', 'ncrna_seq'),
            ('ssRNA-seq', 'ssrna_seq'), ('RIP-Seq', 'rip_seq'), ('Hi-C', 'hi_c'),
            ('OTHER', geo.UNKNOWN_SEQ), ('RNA-Seq', geo.UNKNOWN_SEQ), ('', geo.UNKNOWN_SEQ),
        ):
            with self.subTest(strategy=strategy):
                sample_type = geo.sample_catalog_seq_type({'library_strategy': strategy})
                self.assertEqual(sample_type, expected)
                row = {'title': 'RNA expression profiling'}
                self.assertEqual(geo.catalog_seq_type(row, sample_seq_type=sample_type), expected)
        row = {'title': 'HITS-CLIP-seq of colorectal cancer cells'}
        self.assertEqual(geo.catalog_seq_type(row, sample_seq_type='rip_seq'), 'hits_clip_seq')

    def test_catalog_types_joint_rna_and_protein_assays_as_multiomics(self):
        row = {'title': 'Profiling colonic tissue', 'geo_overall_design': 'We performed ExCITE-seq.'}
        self.assertEqual(geo.catalog_seq_type(row), geo.MULTIOMICS_SEQ)
        row['geo_overall_design'] = 'Single-cell RNA-seq with CITE-seq and V(D)J profiling.'
        self.assertEqual(
            geo.catalog_seq_type(row, sample_seq_type=geo.SINGLE_CELL_SEQ), geo.MULTIOMICS_SEQ,
        )
        row['geo_overall_design'] = 'Tissues were analyzed.'
        self.assertEqual(geo.catalog_seq_type(row, summary='We applied ExCITE-seq.'), geo.MULTIOMICS_SEQ)
        row = {'title': 'CITE-seq of sorted cells',
               'geo_overall_design': 'Specimens were labeled with HTO antibodies before scRNA-seq.'}
        self.assertEqual(geo.catalog_seq_type(row), geo.SINGLE_CELL_SEQ)
        sample = {'library_strategy': 'OTHER', 'data_processing': 'Raw ADT counts. Library strategy: CITE-seq'}
        self.assertEqual(geo.sample_catalog_seq_type(sample), geo.MULTIOMICS_SEQ)
        sample['data_processing'] = 'Features include genes and HTO. Library strategy: CITE-seq'
        self.assertEqual(geo.sample_catalog_seq_type(sample), geo.UNKNOWN_SEQ)
        row = {'title': 'Multi-omic study of organoids', 'geo_overall_design': 'Bulk RNA-seq of organoids.'}
        self.assertEqual(geo.catalog_seq_type(row), geo.CATALOG_BULK_SEQ)

    def test_catalog_recognizes_gro_seq_from_study_fields(self):
        for title, summary, design in (
            ('GRO-seq of matched samples', '', 'Run-on experiment in cultured cells'),
            ('Transcription profiling', 'We performed GROseq in cultured cells.', ''),
            ('Transcription profiling', '', 'Global run-on sequencing of matched samples'),
        ):
            row = {'title': title, 'geo_overall_design': design}
            with self.subTest(title=title, summary=summary, design=design):
                self.assertEqual(
                    geo.catalog_seq_type(row, summary=summary, sample_seq_type=geo.CATALOG_BULK_SEQ),
                    'gro_seq',
                )
        self.assertEqual(
            geo.catalog_seq_type({'title': 'ChRO-seq of matched samples'}),
            'chro_seq',
        )

    def test_catalog_derives_labels_from_explicit_assay_names(self):
        for row, summary, expected in (
            ({'title': 'POINT-seq of cultured cells'}, '', 'point_seq'),
            ({'title': 'Transcription profiling', 'geo_overall_design': 'We performed DRUG-seq.'}, '', 'drug_seq'),
            ({'title': 'Transcription profiling'}, 'We used TT-seq.', 'tt_seq'),
            ({'title': 'Transcription profiling on an Illumina Next-Seq'}, '', geo.UNKNOWN_SEQ),
            ({'title': 'POINT-seq and TT-seq comparison'}, '', geo.UNKNOWN_SEQ),
            ({'title': 'CITE-seq of cells'}, '', geo.MULTIOMICS_SEQ),
        ):
            with self.subTest(row=row, summary=summary):
                self.assertEqual(geo.catalog_seq_type(row, summary=summary), expected)

    def test_catalog_recognizes_drop_seq_as_single_cell_rna_seq(self):
        for row, summary in (
            ({'title': 'Drop-seq of colorectal cancer cells'}, None),
            ({'title': 'Transcriptome landscape of DNA-damage response at single-cell resolution',
              'geo_overall_design': 'A total of 10 Drop-seq experiments were run.'}, None),
            ({'title': 'Expression profiling'}, 'Libraries were prepared with Drop-seq.'),
        ):
            with self.subTest(row=row, summary=summary):
                self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.SINGLE_CELL_SEQ)

    def test_sample_library_strategy_can_be_recovered_from_processing_notes(self):
        sample = {'library_strategy': 'OTHER', 'library_source': 'transcriptomic',
                  'data_processing': 'Reads were aligned.\nLibrary strategy: Transient transcriptome sequencing (TT-seq)'}
        self.assertEqual(geo.sample_catalog_seq_type(sample), 'tt_seq')
        self.assertEqual(
            geo.catalog_seq_type({'title': 'Expression profiling'}, sample_seq_type=geo.sample_catalog_seq_type(sample)),
            'tt_seq',
        )
        self.assertEqual(geo.sample_catalog_seq_type({**sample, 'library_strategy': 'RIP-Seq'}), 'rip_seq')
        self.assertEqual(geo.sample_catalog_seq_type({**sample, 'library_source': 'transcriptomic single cell'}),
                         geo.SINGLE_CELL_SEQ)
        self.assertEqual(geo.sample_catalog_seq_type({**sample, 'data_processing': '*library strategy: GeoMx DSP (RNA-seq)'}),
                         'spatial_transcriptomics')
        self.assertEqual(geo.sample_catalog_seq_type({**sample, 'data_processing': 'Library strategy = RNA-Seq'}),
                         geo.CATALOG_BULK_SEQ)
        self.assertEqual(geo.sample_catalog_seq_type({**sample, 'data_processing': 'Reads were compared against TT-seq.'}),
                         geo.UNKNOWN_SEQ)
        ribo = {**sample, 'data_processing': 'Library strategy: Ribo-seq'}
        self.assertEqual(geo.sample_catalog_seq_type(ribo), geo.RIBO_SEQ)
        self.assertEqual(geo.sample_catalog_seq_type({**ribo, 'title': 'Disome-seq replicate 1'}), geo.UNKNOWN_SEQ)
        self.assertEqual(geo.sample_catalog_seq_type({**ribo, 'title': 'Riboseq_RNA_APCdef_rep1'}), geo.UNKNOWN_SEQ)

    def test_catalog_keeps_separate_assays_in_the_same_series(self):
        row = {'title': 'Expression profiling of cultured cells',
               'geo_overall_design': 'mRNA and small-RNA profiles were generated by deep sequencing.'}
        summary = 'We performed RNA-Seq and small RNA-Seq. Small RNA-Seq detected differentially expressed miRNAs.'
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), 'rna_seq_bulk; mirna_seq')
        self.assertEqual(geo.catalog_seq_type(row), 'rna_seq_bulk; small_rna_seq')
        row['geo_overall_design'] += ' A second comparison used RNA-seq and ChRO-seq.'
        self.assertEqual(geo.catalog_seq_type(row), 'rna_seq_bulk; small_rna_seq; chro_seq')
        row['geo_overall_design'] = 'Bulk RNA-seq of cultured cells.'
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), geo.CATALOG_BULK_SEQ)

        library_types = geo.combine_study_library_types({geo.CATALOG_BULK_SEQ, 'mirna_seq'})
        self.assertEqual(geo.catalog_seq_type(row, sample_seq_type=library_types), 'rna_seq_bulk; mirna_seq')
        self.assertEqual(
            geo.combine_study_library_types({geo.CATALOG_BULK_SEQ, geo.SINGLE_CELL_SEQ}),
            geo.UNKNOWN_SEQ,
        )
        row = {'title': 'Translation in cultured cells', 'geo_overall_design':
               'Ribosome profiling and mRNA sequening of treated and control cells.'}
        self.assertEqual(geo.catalog_seq_type(row), 'rna_seq_bulk; ribo_seq')
        row['geo_overall_design'] = 'We performed mRNA sequencing with matched ribosome profiling.'
        self.assertEqual(geo.catalog_seq_type(row), 'rna_seq_bulk; ribo_seq')
        row['geo_overall_design'] = (
            'Riboseq (samples titled Riboseq_Ribo*) and corresponding RNA-seq '
            '(samples titled Riboseq_RNA*) were performed.'
        )
        self.assertEqual(geo.catalog_seq_type(row, summary=None), 'rna_seq_bulk; ribo_seq')
        row['title'] = 'Translation in cultured cells [Ribo-seq]'
        self.assertEqual(geo.catalog_seq_type(row), geo.RIBO_SEQ)
        self.assertEqual(geo.combine_study_library_types({geo.CATALOG_BULK_SEQ, geo.RIBO_SEQ}),
                         'rna_seq_bulk; ribo_seq')

    def test_catalog_recognizes_ribo_seq_pairs_in_summary_or_with_a_cited_protocol(self):
        row = {'title': 'Gene expression changes in cultured cells'}
        summary = 'We used RNA sequencing and ribosome profiling in cultured cells.'
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), 'rna_seq_bulk; ribo_seq')
        row['geo_overall_design'] = summary + ' We followed previously published protocols.'
        self.assertEqual(geo.catalog_seq_type(row, summary=None), 'rna_seq_bulk; ribo_seq')
        row['geo_overall_design'] = 'We reanalyzed previously published RNA sequencing and ribosome profiling data.'
        self.assertEqual(geo.catalog_seq_type(row, summary=None), geo.UNKNOWN_SEQ)

    def test_catalog_keeps_additional_assays_in_mixed_studies(self):
        long_read = {'library_strategy': 'OTHER', 'library_source': 'transcriptomic',
                     'description': 'ONT long-read sequencing\ntranscript_counts.txt'}
        sample_types = geo.combine_study_library_types({
            geo.CATALOG_BULK_SEQ, 'amplicon_seq', geo.sample_catalog_seq_type(long_read),
        })
        self.assertEqual(geo.sample_catalog_seq_type({**long_read, 'library_source': 'genomic'}), geo.UNKNOWN_SEQ)
        for design, sample_type, expected in (
            ('We performed RNAseq in cultured cells, as well as Ribo-seq and disome-seq.',
             geo.UNKNOWN_SEQ, 'rna_seq_bulk; disome_seq; ribo_seq'),
            ('We performed paired-end RNA-seq and whole exome sequencing.',
             geo.CATALOG_BULK_SEQ, 'rna_seq_bulk; whole_exome_seq'),
            ('We generated bulk RNAseq and m6Aseq libraries and performed single cell RNAseq.',
             geo.CATALOG_BULK_SEQ, 'rna_seq_bulk; merip_seq; single_cell_rna_seq'),
            ('We performed mRNA-seq, ONT long-read sequencing, and polysome-seq.',
             sample_types, 'rna_seq_bulk; amplicon_seq; long_read_rna_seq; polysome_seq'),
        ):
            with self.subTest(design=design):
                row = {'title': 'Expression profiling', 'geo_overall_design': design}
                self.assertEqual(geo.catalog_seq_type(row, summary=None, sample_seq_type=sample_type), expected)

    def test_catalog_recognizes_assay_aliases_and_mislabeled_array(self):
        row = {'title': 'Expression profiling [QuantSeq]'}
        self.assertEqual(geo.catalog_seq_type(row, summary=None), 'quant_seq')
        row['title'] = 'Expression profiling'
        row['geo_overall_design'] = 'RNA was isolated for Quantseq (RNA-seq).'
        self.assertEqual(geo.catalog_seq_type(row, summary=None), 'quant_seq')
        row['geo_overall_design'] = 'SLAMseq of treated and control cells.'
        self.assertEqual(geo.catalog_seq_type(row, summary=None), 'slam_seq')
        row['geo_overall_design'] = 'The lncRNAs were detected by microarray.'
        row['geo_experiment_type'] = 'Expression profiling by high throughput sequencing; Non-coding RNA profiling by array'
        self.assertEqual(geo.catalog_seq_type(row, summary=None), 'microarray')

    def test_catalog_recognizes_pseudouridine_sequencing_from_assay_text(self):
        for design in ('We used pseudouridine sequencing.', 'RNA \u03c8 modification sequencing was performed.',
                       'We generated \u03c8 sequencing data.'):
            with self.subTest(design=design):
                row = {'title': 'RNA pseudouridylation in colorectal cancer', 'geo_overall_design': design}
                self.assertEqual(geo.catalog_seq_type(row, summary=None), 'pseudouridine_seq')

        row['geo_overall_design'] = 'Treatment: PRAISE.'
        self.assertEqual(geo.catalog_seq_type(row), geo.UNKNOWN_SEQ)

    def test_catalog_keeps_mirna_seq_when_conclusion_uses_generic_rna_seq(self):
        row = {'title': 'Next generation sequencing of cultured cells'}
        conclusion = ' Conclusions: RNA-seq technology revealed differences between the cell lines.'
        summary = 'Methods: We prepared a miRNA sequencing library.' + conclusion
        self.assertEqual(geo.catalog_seq_type(row, summary=summary, sample_seq_type=geo.CATALOG_BULK_SEQ),
                         'mirna_seq')
        self.assertEqual(geo.catalog_text_seq_type('we performed mirna sequencing (rna seq)'), 'mirna_seq')
        summary = 'Methods: We performed mRNA sequencing and miRNA sequencing.' + conclusion
        self.assertEqual(geo.catalog_seq_type(row, summary=summary), 'rna_seq_bulk; mirna_seq')

    def test_catalog_uses_geo_array_type_when_assay_remains_unresolved(self):
        row = {'title': 'Expression profiling of colorectal tissues'}
        for experiment_type in (
            'Expression profiling by array',
            'Non-coding RNA profiling by array',
            'Genome variation profiling by genome tiling array',
        ):
            with self.subTest(experiment_type=experiment_type):
                row['geo_experiment_type'] = experiment_type
                self.assertEqual(geo.catalog_seq_type(row), 'microarray')
                self.assertEqual(geo.catalog_seq_type(row, summary='We performed single-cell RNA-seq.'),
                                 geo.SINGLE_CELL_SEQ)
        row['geo_experiment_type'] = 'Non-coding RNA profiling by high throughput sequencing'
        self.assertEqual(geo.catalog_seq_type(row), geo.UNKNOWN_SEQ)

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
