import hashlib
import unittest
from seqlib.structure_tools import parse_structure, structure_observations


class ObservationsTests(unittest.TestCase):
    def test_pdb_evidence_and_zero_occupancy(self):
        line = f'ATOM  {1:5d} {"CA":>4s} {"ALA":3s} A{1:4d}    {1:8.3f}{2:8.3f}{3:8.3f}{0:6.2f}{10:6.2f}          {"C":>2s}'
        source = '\n'.join(['REMARK 465     GLY A   2', 'REMARK 470     ALA  A   1    CB',
                            'SEQRES   1 A    2  ALA GLY', line])
        report = structure_observations(source, format='pdb')
        self.assertEqual(report['source_sha256'], hashlib.sha256(source.encode()).hexdigest())
        self.assertEqual(report['declaration_counts'], {'465': 1, '470': 1})
        self.assertEqual(report['zero_occupancy_atoms'][0]['source_atom_id'], '1')
        self.assertEqual(len(report['seqres_records']), 1)
        self.assertEqual(parse_structure(source, format='pdb')['atoms'][0].x, 1.)
        with self.assertRaises(ValueError):
            structure_observations(source.replace('  0.00', '  1.50'), format='pdb')

    def test_mmcif_categories_and_unknown_occupancy(self):
        source = """data_example
loop_
_atom_site.id
_atom_site.occupancy
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.auth_atom_id
1 0 A 1 CA
2 ? A 2 CA
#
loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
1 1 3
#
loop_
_pdbx_unobs_or_zero_occ_atoms.id
_pdbx_unobs_or_zero_occ_atoms.occupancy_flag
_pdbx_unobs_or_zero_occ_atoms.auth_atom_id
1 0 CB
#
"""
        report = structure_observations(source)
        self.assertEqual(report['declaration_counts'], {'unobserved': 1, 'zero-occupancy': 1})
        self.assertEqual(report['zero_occupancy_atoms'][0]['source_atom_id'], '1')
        self.assertEqual(report['unknown_occupancy_atoms'][0]['source_atom_id'], '2')
        self.assertEqual(report['declarations'][0]['fields']['_pdbx_unobs_or_zero_occ_residues.auth_seq_id'], '3')
