import hashlib
import unittest

from seqlib.structure_cache import load_structure_record


class StructureRecordTests(unittest.TestCase):
    def test_uncached_source_receipt(self):
        line = f'ATOM  {1:5d} {"CA":>4s} {"ALA":3s} A{1:4d}    {1:8.3f}{2:8.3f}{3:8.3f}{1:6.2f}{10:6.2f}          {"C":>2s}'
        record = dict(schema='structure-download/1', text=line, format='pdb',
                      sha256=hashlib.sha256(line.encode()).hexdigest())
        structure, observations, hit = load_structure_record(record)
        self.assertFalse(hit)
        self.assertEqual(structure['atoms'][0].x, 1.)
        self.assertEqual(observations['source_sha256'], record['sha256'])
        with self.assertRaisesRegex(ValueError, 'SHA-256'):
            load_structure_record(dict(record, sha256='wrong'))
        with self.assertRaisesRegex(ValueError, 'numeric row codec'):
            load_structure_record(record, cache={})
