import csv
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from assay_classification import ASSAY_MAPPING, ASSAY_MAPPING_VERSION, CATEGORY_BY_ASSAY, study_assays
import server


class AssayClassificationTests(unittest.TestCase):
    def test_registry_has_unique_types_and_valid_references(self):
        declared = [assay for assays in ASSAY_MAPPING['categories'].values() for assay in assays]
        self.assertEqual(len(ASSAY_MAPPING['categories']), 10)
        self.assertEqual(len(declared), len(set(declared)))
        self.assertRegex(ASSAY_MAPPING_VERSION, r'^1\.\d+\.\d+$')
        mappings = [ASSAY_MAPPING['labels'], *ASSAY_MAPPING['studies'].values()]
        for mapping in mappings:
            for definition in mapping.values():
                self.assertIn(definition['type'], CATEGORY_BY_ASSAY)
                self.assertTrue(set(definition.get('components', ())) <= CATEGORY_BY_ASSAY.keys())
        for status, assay in ASSAY_MAPPING['fallbacks'].items():
            self.assertEqual(CATEGORY_BY_ASSAY[assay], 'Other or unclassified', status)

    def test_aliases_normalize_without_rewriting_the_source_label(self):
        values = {
            'bulk_rna_seq': 'Bulk RNA-seq',
            'RNA-seq bulk': 'Bulk RNA-seq',
            'Bulk_RNA_Seq(nCounter)': 'NanoString nCounter (gene expression)',
            'Drop–seq': 'Single-cell RNA-seq',
            'scRNA-seq': 'Single-cell RNA-seq',
            'sPOINT-seq': 'POINT-seq',
            'CAGE': 'CAGE',
        }
        for original, expected in values.items():
            with self.subTest(original=original):
                assignment, = study_assays(original, 'GSE123')
                self.assertEqual(assignment['original_seq_type'], original)
                self.assertEqual(assignment['assay_type'], expected)
                self.assertEqual(assignment['mapping_status'], 'mapped')

    def test_blank_unknown_and_novel_labels_remain_in_other_category(self):
        values = (
            (None, 'missing', 'Assay not reported'),
            (' ; ', 'missing', 'Assay not reported'),
            ('Unknown', 'unknown', 'Unknown assay'),
            ('not reported', 'unknown', 'Unknown assay'),
            ('novel_seq', 'unmapped', 'Unclassified assay'),
        )
        for value, status, name in values:
            with self.subTest(value=value):
                assignment, = study_assays(value, 'GSE123')
                self.assertEqual(assignment['mapping_status'], status)
                self.assertEqual(assignment['assay_type'], name)
                self.assertEqual(assignment['assay_category'], 'Other or unclassified')

        assays = study_assays('rna_seq_bulk; Unknown', 'GSE123')
        self.assertEqual([assay['mapping_status'] for assay in assays], ['mapped', 'unknown'])

    def test_reviewed_context_overrides_only_the_named_series_and_label(self):
        for accession, original, kind, category in (
            ('GSE219877', 'bru_seq', 'Bulk RNA-seq', 'Bulk gene expression'),
            ('GSE248663', 'bulk_rna_seq(nCounter)', 'NanoString nCounter (miRNA)', 'Non-coding RNA profiling'),
            ('GSE240339', 'microarray', 'Array CGH', 'Other or unclassified'),
            ('GSE280315', 'spatial_transcriptomics', 'Visium HD', 'Spatial transcriptomics'),
            ('GSE280312', 'spatial_transcriptomics', 'Single-cell RNA-seq + TCR-seq', 'Multi-omics'),
        ):
            with self.subTest(accession=accession):
                assignment, = study_assays(original, accession)
                self.assertEqual(assignment['mapping_status'], 'reviewed')
                self.assertEqual((assignment['assay_type'], assignment['assay_category']), (kind, category))
                self.assertNotEqual(study_assays(original, 'GSE123')[0]['assay_type'], kind)
        self.assertEqual(study_assays('rna_seq_bulk', 'GSE280312')[0]['assay_type'], 'Bulk RNA-seq')

    def test_separate_assays_and_multiomics_components(self):
        assignments = study_assays('rna_seq_bulk; ribo_seq; ribo_seq', 'GSE106858')
        self.assertEqual([a['assay_type'] for a in assignments], ['Bulk RNA-seq', 'Ribo-seq'])
        self.assertFalse(any(a['components'] for a in assignments))

        def component_types(assignment):
            return {item['assay_type'] for item in assignment['components']}

        excite, = study_assays('multiomics', 'GSE303880')
        self.assertEqual(component_types(excite), {
            'Single-cell RNA-seq', 'Cell-surface protein profiling', 'TCR sequencing', 'BCR sequencing',
        })
        partial, = study_assays('multiomics', 'GSE309239')
        self.assertEqual((partial['assay_category'], partial['mapping_status']), ('Multi-omics', 'partial'))
        self.assertEqual(component_types(partial), {'Single-cell RNA-seq', 'Cell-surface protein profiling'})
        _, paired = study_assays('rna_seq_bulk; whole_exome_seq', 'GSE157004')
        self.assertEqual(component_types(paired), {'Bulk RNA-seq', 'Whole-exome sequencing'})

    def test_study_endpoint_keeps_raw_value_and_classifies_older_records(self):
        with TemporaryDirectory() as folder:
            path = Path(folder).resolve() / 'catalog.sqlite'
            with sqlite3.connect(path) as db:
                db.execute('CREATE TABLE studies (gse TEXT PRIMARY KEY, seq_type TEXT)')
                original = ' rna_seq_bulk; ribo_seq '
                db.execute('INSERT INTO studies VALUES (?, ?)', ('GSE106858', original))
            db.close()
            with patch.object(server, 'CATALOG_DB', path):
                response = server.app.test_client().get('/api/studies')
                self.assertEqual(response.status_code, 200)
                row, = response.json
                self.assertEqual(row['seq_type'], original)
                self.assertEqual(row['assay_mapping_version'], ASSAY_MAPPING_VERSION)
                self.assertEqual([x['assay_type'] for x in row['assays']], ['Bulk RNA-seq', 'Ribo-seq'])

                with sqlite3.connect(path) as db:
                    db.execute('ALTER TABLE studies DROP COLUMN seq_type')
                db.close()
                row, = server.app.test_client().get('/api/studies').json
                self.assertEqual(row['assays'][0]['mapping_status'], 'missing')

    def test_current_catalog_labels_are_covered(self):
        catalog = Path(__file__).resolve().parents[1] / 'Geo_studies_metadata.csv'
        with catalog.open(encoding='utf-8-sig', newline='') as stream:
            membership = set()
            for row in csv.DictReader(stream):
                self.assertNotIn(row['gse'], membership)
                membership.add(row['gse'])
                classifications = study_assays(row['seq_type'], row['gse'])
                self.assertTrue(classifications)
                for assay in classifications:
                    self.assertNotEqual(assay['mapping_status'], 'unmapped', (row['gse'], row['seq_type']))


if __name__ == '__main__':
    unittest.main()
