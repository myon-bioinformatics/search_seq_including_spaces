import copy
import json
import unittest
from dataclasses import replace

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import K_COULOMB, vacuum_evaluate


def fixture(charges=(1, 1), spacing=10, epsilon=0):
    atoms = [Atom(str(i+1), "CA", "C", "ALA", "A", str(i+1), "1", "", i*spacing, 0, 0)
             for i in range(len(charges))]
    structure = {"atoms": atoms, "source_sha256": "fixture"}
    params = {"schema": "vacuum-forcefield/1", "source_sha256": "fixture", "bonds": [],
              "sites": [{"atom_id": a.id, "charge_e": c, "sigma_nm": 0.3,
                         "epsilon_kj_mol": epsilon} for a, c in zip(atoms, charges)]}
    return structure, params


class VacuumTests(unittest.TestCase):
    def test_coulomb_and_equal_opposite_forces(self):
        s, p = fixture()
        doc = vacuum_evaluate(s, p)
        self.assertAlmostEqual(doc["energy_kj_mol"]["total"], K_COULOMB)
        self.assertAlmostEqual(doc["forces_kj_mol_nm"][0][0], -K_COULOMB)
        self.assertAlmostEqual(sum(row[0] for row in doc["forces_kj_mol_nm"]), 0)
        self.assertEqual(doc["visualization"]["positions"]["a1"], [10, 0, 0])
        p["sites"][1]["charge_e"] = -1
        opposite = vacuum_evaluate(s, p)
        self.assertAlmostEqual(opposite["energy_kj_mol"]["total"], -K_COULOMB)
        self.assertGreater(opposite["forces_kj_mol_nm"][0][0], 0)

    def test_lennard_jones_force_at_sigma(self):
        s, p = fixture((0, 0), spacing=3, epsilon=1)
        doc = vacuum_evaluate(s, p)
        self.assertAlmostEqual(doc["energy_kj_mol"]["total"], 0)
        self.assertAlmostEqual(doc["forces_kj_mol_nm"][0][0], -80)

    def test_bond_exclusion_and_one_three(self):
        s, p = fixture((1, 1, 1, 1))
        p["bonds"] = [{"atoms": [i, i+1], "r0_nm": 1, "k_kj_mol_nm2": 100}
                      for i in range(3)]
        p["pair_scales"] = [{"atoms": [0, 3], "coulomb": 0.5, "lj": 0}]
        doc = vacuum_evaluate(s, p)
        self.assertEqual(doc["nonbonded_pair_count"], 1)
        self.assertEqual(doc["excluded_pair_count"], 5)
        self.assertAlmostEqual(doc["energy_kj_mol"]["total"], K_COULOMB/6)
        self.assertEqual(len(doc["visualization"]["edges"]), 3)

    def test_bond_stretch_and_numeric_force_gradient(self):
        s, p = fixture((0.8, -0.6), spacing=4, epsilon=0.5)
        doc = vacuum_evaluate(s, p)
        actual = doc["forces_kj_mol_nm"][1][0]
        h = 1e-5  # nm
        def energy(shift):
            atoms = [s["atoms"][0], replace(s["atoms"][1], x=4+10*shift)]
            return vacuum_evaluate({**s, "atoms": atoms}, p)["energy_kj_mol"]["total"]
        self.assertAlmostEqual(actual, -(energy(h)-energy(-h))/(2*h), places=4)
        p["bonds"] = [{"atoms": [0, 1], "r0_nm": 0.3, "k_kj_mol_nm2": 100}]
        doc = vacuum_evaluate(s, p)
        self.assertAlmostEqual(doc["energy_kj_mol"]["total"], 0.5)
        self.assertAlmostEqual(doc["forces_kj_mol_nm"][0][0], 10)

    def test_fail_closed(self):
        mutations = [
            lambda s,p: p["sites"][0].update(atom_id="wrong"),
            lambda s,p: p["sites"][0].update(charge_e=float("nan")),
            lambda s,p: p["sites"][0].update(sigma_nm=0),
            lambda s,p: p.update(source_sha256="wrong"),
            lambda s,p: p.update(bonds=[{"atoms": [0, 0], "r0_nm": 1, "k_kj_mol_nm2": 1}]),
            lambda s,p: p.update(pair_scales=[{"atoms": [0, 1], "coulomb": 2, "lj": 0}]),
            lambda s,p: s["atoms"].__setitem__(1, replace(s["atoms"][1], altloc="B")),
            lambda s,p: s["atoms"].__setitem__(1, replace(s["atoms"][1], model="2")),
            lambda s,p: s["atoms"].__setitem__(1, replace(s["atoms"][1], x=0)),
        ]
        for mutate in mutations:
            s,p = fixture()
            mutate(s,p)
            with self.subTest(mutate=mutate), self.assertRaises(ValueError):
                vacuum_evaluate(s,p)

    def test_determinism(self):
        s,p = fixture()
        doc = vacuum_evaluate(s,p)
        self.assertEqual(json.dumps(doc,sort_keys=True,allow_nan=False),
                         json.dumps(vacuum_evaluate(s,p),sort_keys=True,allow_nan=False))


if __name__ == "__main__":
    unittest.main()
