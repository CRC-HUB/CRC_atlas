import gzip
from pathlib import Path
import shutil
import sqlite3
import tempfile
import unittest

from sync_supabase import load_snapshot, SNAPSHOT, SAMPLE_COLUMNS


class SnapshotTests(unittest.TestCase):
    def test_checked_in_snapshot(self):
        digest, rows = load_snapshot(SNAPSHOT)
        self.assertEqual(len(digest), 64)
        self.assertGreater(len(rows['studies']), 0)
        self.assertGreater(len(rows['samples']), 0)
        self.assertTrue(all(row[SAMPLE_COLUMNS.index('condition')] for row in rows['samples']))

    def test_rejects_condition_outside_study_labels(self):
        with tempfile.TemporaryDirectory() as directory:
            altered = Path(directory) / 'bad_condition.sqlite.gz'
            db = sqlite3.connect(':memory:')
            db.deserialize(gzip.decompress(SNAPSHOT.read_bytes()))
            try:
                db.execute("UPDATE samples SET condition='not a study condition' WHERE gsm=(SELECT min(gsm) FROM samples)")
                db.commit()
                altered.write_bytes(gzip.compress(db.serialize()))
            finally:
                db.close()
            with self.assertRaisesRegex(ValueError, 'Invalid study condition assignment'):
                load_snapshot(altered)

    def test_rejects_incomplete_roster(self):
        with tempfile.TemporaryDirectory() as directory:
            raw = Path(directory) / 'catalog.sqlite'
            with gzip.open(SNAPSHOT, 'rb') as src, raw.open('wb') as dst:
                shutil.copyfileobj(src, dst)
            db = sqlite3.connect(raw)
            try:
                db.execute('DELETE FROM samples WHERE gsm = (SELECT min(gsm) FROM samples)')
                db.commit()
            finally:
                db.close()
            altered = Path(directory) / 'bad.sqlite.gz'
            with raw.open('rb') as src, gzip.open(altered, 'wb') as dst:
                shutil.copyfileobj(src, dst)
            with self.assertRaisesRegex(ValueError, 'sample roster disagrees'):
                load_snapshot(altered)

    def test_rejects_invalid_snapshot(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'bad.sqlite.gz'
            with gzip.open(path, 'wb') as stream:
                stream.write(b'not a sqlite database')
            with self.assertRaises(sqlite3.Error):
                load_snapshot(path)


if __name__ == '__main__':
    unittest.main()
