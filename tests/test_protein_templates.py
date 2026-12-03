"""CCD parsing and strict standard topology, independent of optional providers."""
import math
import unittest
from seqlib.protein_templates import parse_ccd_template, residue_topology, build_template_bank
from seqlib.protein.residues import CANONICAL, RESIDUES

# Reduced CCD ALA data: ideal fields and heavy connectivity only.
# Reference https://files.rcsb.org/ligands/view/ALA.cif
ALA="""data_ALA
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.pdbx_stereo_config
_chem_comp_atom.pdbx_model_Cartn_x_ideal
_chem_comp_atom.pdbx_model_Cartn_y_ideal
_chem_comp_atom.pdbx_model_Cartn_z_ideal
ALA N N N -0.966 0.493 1.500
ALA CA C S 0.257 0.418 0.692
ALA C C N -0.094 0.017 -0.716
ALA O O N -1.056 -0.682 -0.923
ALA CB C N 1.204 -0.620 1.296
ALA OXT O N 0.661 0.439 -1.742
ALA H H N -1.383 -0.425 1.482
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
ALA N CA SING N
ALA N H SING N
ALA CA C SING N
ALA CA CB SING N
ALA C O DOUB N
ALA C OXT SING N
#
"""


class CCDTemplateTests(unittest.TestCase):
    def test_reference_subset_and_excluded_terminal_atoms(self):
        result=parse_ccd_template(ALA,'A',source='reduced ALA CCD fixture')
        self.assertEqual(set(result['atoms']),{'N','CA','C','O','CB'})
        self.assertEqual(result['atoms']['CA']['stereo'],'S')
        self.assertEqual(result['atoms']['CB']['position'],[1.204,-.620,1.296])
        self.assertIn({'atoms':['C','O'],'order':'DOUB','aromatic':False},result['bonds'])

    def test_canonical_counts_and_ring_closure(self):
        counts=dict(zip('ACDEFGHIKLMNPQRSTVWY',(5,6,8,9,11,4,10,8,9,8,8,8,7,9,11,6,7,7,14,12)))
        self.assertEqual(set(counts),set(CANONICAL))
        for code,count in counts.items():
            names,edges=residue_topology(code)
            self.assertEqual(len(names),count,code)
            self.assertTrue(all(a in names and b in names for a,b in edges))
        self.assertIn(('CD','N'),residue_topology('P')[1])
        self.assertIn(('CE2','CZ2'),residue_topology('W')[1])

    def test_missing_duplicate_invalid_and_wrong_component_rejected(self):
        for bad in (ALA.replace('ALA CA CB SING N\n',''),
                    ALA.replace('ALA CA CB SING N','ALA CA CB SING N\nALA CA CB SING N'),
                    ALA.replace('1.204 -0.620 1.296','? -0.620 1.296'),
                    ALA.replace('ALA C O DOUB N','ALA C CB DOUB N')):
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                parse_ccd_template(bad,'A')
        with self.assertRaises(ValueError):
            parse_ccd_template(ALA,'G')
        with self.assertRaises(ValueError):
            build_template_bank(lambda _: (ALA,'wrong fixture'))
