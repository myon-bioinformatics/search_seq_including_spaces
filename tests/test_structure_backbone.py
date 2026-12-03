"""Guide paths retain deposited atoms, not invented bonds or coordinates."""
import unittest

from seqlib.structure_tools import Atom, structure_graph, structure_backbone_paths


def atom(identity, chain, residue, number, name, x, altloc='', hetero=False):
    return Atom(identity, name, 'C', residue, chain, number, '1', altloc,
                x, 0., 0., hetero)


class StructureBackboneTests(unittest.TestCase):
    def test_polymer_paths_and_discontinuities(self):
        atoms = [
            atom('1', 'A', 'ALA', '1', 'CA', 0.),
            atom('2', 'A', 'GLY', '2', 'CA', 3.8),
            atom('3', 'A', 'GLY', '4', 'CA', 7.6),
            atom('4', 'A', 'ALA', '5', 'N', 8.),
            atom('5', 'A', 'ALA', '6', 'CA', 11.4),
            atom('6', 'A', 'ALA', '7', 'CA', 40.),
            atom('7', 'A', 'ALA', '8', 'CA', 43.8, 'A'),
            atom('8', 'A', 'ALA', '8', 'CA', 44., 'B'),
            atom('9', 'A', 'ALA', '9', 'CA', 47.6),
            atom('10', 'A', 'ALA', '10A', 'CA', 49.),
            atom('11', 'A', 'ALA', '11', 'CA', 51.4),
            atom('12', 'E', 'DA', '1', "C4'", 0.),
            atom('13', 'E', 'DT', '2', "C4'", 6.),
            atom('14', 'F', 'DA', '1', "C4'", 1.),
            atom('15', 'F', 'DT', '2', "C4'", 7.),
            atom('16', 'F', 'HOH', '3', 'O', 8., hetero=True),
        ]
        graph = structure_graph({'atoms': atoms, 'source_sha256': 'fixture'}, cutoff=2.)
        paths = structure_backbone_paths(graph)
        self.assertEqual(paths, [
            {'chain': 'A', 'kind': 'protein', 'atom_ids': ['a0', 'a1']},
            {'chain': 'A', 'kind': 'protein', 'atom_ids': ['a2']},
            {'chain': 'A', 'kind': 'protein', 'atom_ids': ['a4']},
            {'chain': 'A', 'kind': 'protein', 'atom_ids': ['a5']},
            {'chain': 'A', 'kind': 'protein', 'atom_ids': ['a8']},
            {'chain': 'A', 'kind': 'protein', 'atom_ids': ['a10']},
            {'chain': 'E', 'kind': 'dna', 'atom_ids': ['a11', 'a12']},
            {'chain': 'F', 'kind': 'dna', 'atom_ids': ['a13', 'a14']},
        ])
        self.assertEqual(graph['nodes'][0]['type'], 'Model')

    def test_incompatible_alternate_locations_are_not_joined(self):
        atoms = [atom('1', 'A', 'ALA', '1', 'CA', 0., 'A'),
                 atom('2', 'A', 'ALA', '2', 'CA', 3.8, 'B')]
        graph = structure_graph({'atoms': atoms, 'source_sha256': 'fixture'})
        self.assertEqual([p['atom_ids'] for p in structure_backbone_paths(graph)],
                         [['a0'], ['a1']])

    def test_invalid_schema(self):
        with self.assertRaises(ValueError):
            structure_backbone_paths({'schema': 'other'})
