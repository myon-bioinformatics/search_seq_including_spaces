"""Opt-in integration test with the real sibling APIs and synthetic PDB."""
import hashlib
import unittest

from structure_report import build_report, acquire_pdb


def pdb_line(i, atom, res, chain, number, x, y):
    return (f'ATOM  {i:5d} {atom:^4s} {res:>3s} {chain}{number:4d}    '
            f'{x:8.3f}{y:8.3f}{0.:8.3f}{1.:6.2f}{20.:6.2f}          {"C":>2s}')


class StructureReportTest(unittest.TestCase):
    def test_four_provider_report(self):
        data = '\n'.join([pdb_line(1, 'CA', 'ALA', 'A', 1, 0., 0.),
                          pdb_line(2, 'CA', 'GLY', 'A', 2, 3.8, 0.),
                          pdb_line(3, "C4'", 'DA', 'E', 1, 0., 5.),
                          pdb_line(4, "C4'", 'DT', 'E', 2, 6., 5.),
                          pdb_line(5, "C4'", 'DT', 'F', 1, 0., 9.),
                          pdb_line(6, "C4'", 'DA', 'F', 2, 6., 9.)]) + '\n'
        record = dict(schema='structure-download/1', id='synthetic', format='pdb',
                      text=data, source='fixture', sha256=hashlib.sha256(data.encode()).hexdigest())
        graph, paths, figure, table, page = build_report(record)
        self.assertEqual(graph['source_sha256'], record['sha256'])
        self.assertEqual([p['atom_ids'] for p in paths],
                         [['a0', 'a1'], ['a2', 'a3'], ['a4', 'a5']])
        self.assertIn('Guide points', table)
        self.assertIn('Plotly.newPlot', page)
        self.assertEqual([b['label'] for b in figure['layout']['updatemenus'][0]['buttons']],
                         ['All polymer guides', 'DNA only',
                          'PROTEIN only', 'All atoms + guides'])
        self.assertEqual({t['meta']['chain'] for t in figure['data'] if t.get('meta', {}).get('kind')},
                         {'A', 'E', 'F'})
        with self.assertRaises(ValueError):
            build_report(dict(record, sha256='wrong'))


    def test_offline_cache_hit_and_miss(self):
        from cacherecycle import BinaryCache
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as root:
            cache = BinaryCache(root)
            url = 'https://files.rcsb.org/download/3KMD.cif'
            cache[hashlib.sha256(url.encode()).hexdigest()] = b'data_fixture\n'
            result = acquire_pdb('3KMD', cache, offline=True)
            self.assertEqual(result['text'], 'data_fixture\n')
            with self.assertRaises(ValueError):
                acquire_pdb('1CRN', cache, offline=True)
