import gzip
import importlib
from pathlib import Path
import tempfile
import unittest

select = importlib.import_module('01_select_samples').select
check = importlib.import_module('02_check_duplicates').check
block = importlib.import_module('03_merge_counts').block


class IntegrationTests(unittest.TestCase):
    def setUp(self):
        self.rules = dict(Tumor=['primary'], Normal=['adjacent'], exclude=['metastasis'],
                          pattern=r'patient-(\d+)', pairs_only=True, expected=[1, 1])
        self.roster = {f'GSM{i}': dict(title=f'patient-{i//2}', condition=label, gse_ids='["GSE1"]',
                                       biosample='', source_name='', instrument_model='', library_selection='', characteristics='')
                       for i, label in enumerate(('primary', 'adjacent', 'primary', 'adjacent', 'metastasis'))}

    def test_pairing_and_exclusion_audit(self):
        kept, audit = select('GSE1', self.rules, self.roster, ['GSM0','GSM1','GSM2','GSM4'])
        self.assertEqual([r['gsm'] for r in kept], ['GSM1','GSM0'])
        self.assertEqual({r['patient_id'] for r in kept}, {'GSE1:0'})
        self.assertEqual([r['exclusion'] for r in audit[2:]],
                         ['incomplete pair','absent from count matrix','other condition'])

    def test_unknown_group_or_duplicate_patient_arm_fails(self):
        for label in ('unknown', 'primary'):
            self.roster['GSM1']['condition'] = label
            with self.assertRaises(ValueError):
                select('GSE1', self.rules, self.roster, list(self.roster))

    def test_missing_hash_does_not_count_as_overlap(self):
        rows = [dict(gsm=g, gse='GSE1', biosample='') for g in self.roster]
        records = {g: dict(status='verified', runs=[dict(ReadHash='')]) for g in self.roster}
        records['GSM1']['runs'][0]['ReadHash'] = 'A'*32
        records['GSM3']['runs'][0]['ReadHash'] = 'a'*32
        report, hits = check(rows, records)
        self.assertEqual(sum(r['complete_hashes'] for r in report), 2)
        self.assertEqual([r['gsms'] for r in hits], ['GSM1|GSM3'])

    def test_integer_matrix_alignment(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/'tiny.tsv.gz'
            for value in ('5', '-1', '2.5', 'NaN'):
                with gzip.open(path, 'wt') as stream:
                    stream.write(f'GeneID\tGSM1\tGSM2\n12\t{value}\t9\n')
                if value == '5':
                    self.assertEqual(block(path, ['GSM2','GSM1'], 1)[1].tolist(), [[9,5]])
                else:
                    with self.assertRaises(ValueError):
                        block(path, ['GSM2','GSM1'], 1)


if __name__ == '__main__':
    unittest.main()
