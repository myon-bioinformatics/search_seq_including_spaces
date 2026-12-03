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


    def test_explicit_vacuum_and_missingness_gate(self):
        lines = [pdb_line(1, 'CA', 'ALA', 'A', 1, 0., 0.),
                 pdb_line(2, 'CA', 'GLY', 'A', 2, 3.8, 0.)]
        def receipt(text):
            return dict(schema='structure-download/1', id='synthetic',
                        format='pdb', text=text, source='fixture',
                        sha256=hashlib.sha256(text.encode()).hexdigest())
        parameters = dict(schema='vacuum-forcefield/1', sites=[
            dict(atom_id='1', charge_e=0.1, sigma_nm=0.3, epsilon_kj_mol=0.),
            dict(atom_id='2', charge_e=-0.1, sigma_nm=0.3, epsilon_kj_mol=0.),
        ])
        record = receipt('\n'.join(lines) + '\n')
        graph, *_ = build_report(record, parameters=parameters)
        evaluation = graph['vacuum_evaluation']
        self.assertAlmostEqual(evaluation['energy_kj_mol']['total'],
                               -138.935458 * 0.01 / 0.38)
        self.assertIn('observed atoms only', evaluation['observation_scope'])
        partial = receipt('REMARK 465     GLY A   3\n' + record['text'])
        with self.assertRaisesRegex(ValueError, 'missingness'):
            build_report(partial, parameters=parameters)
        graph, *_ = build_report(partial, parameters=parameters, allow_partial=True)
        self.assertIn('vacuum_evaluation', graph)
        zero_line = lines[0][:54] + '  0.00' + lines[0][60:]
        zero = receipt(zero_line + '\n' + lines[1] + '\n')
        graph, paths, *_ = build_report(zero)
        self.assertEqual([p['atom_ids'] for p in paths], [['a1']])
        self.assertEqual(graph['observations']['zero_occupancy_atoms'][0]['source_atom_id'], '1')
        with self.assertRaisesRegex(ValueError, 'occupancy'):
            build_report(zero, parameters=parameters, allow_partial=True)


    def test_parsed_cache_reuses_exact_numeric_rows_without_reparse(self):
        from cacherecycle import BinaryCache
        from tempfile import TemporaryDirectory
        from unittest.mock import patch
        source = '\n'.join([pdb_line(1, 'CA', 'ALA', 'A', 1, -0., 0.),
                            pdb_line(2, 'CA', 'GLY', 'A', 2, 3.8, 0.)]) + '\n'
        record = dict(schema='structure-download/1', id='fixture', format='pdb',
                      text=source, source='fixture',
                      sha256=hashlib.sha256(source.encode()).hexdigest())
        with TemporaryDirectory() as root:
            cache = BinaryCache(root)
            initial = build_report(record, parsed_cache=cache)
            with patch('seqlib.structure_cache.parse_structure', side_effect=AssertionError('reparse')), \
                    patch('seqlib.structure_cache.structure_observations', side_effect=AssertionError('rescan')):
                repeated = build_report(record, parsed_cache=cache)
            self.assertEqual(initial, repeated)
            with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
                build_report(dict(record, sha256='wrong'), parsed_cache=cache)
