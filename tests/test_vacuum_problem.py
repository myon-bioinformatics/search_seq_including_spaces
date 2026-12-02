"""SSIS ownership of coordinate units and optimizer-facing gradient signs."""
import copy
import math
import unittest

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import vacuum_evaluate
from seqlib.vacuum_problem import prepare_vacuum


def fixture():
    atoms = [Atom(str(i+1), "CA", "C", "ALA", "A", str(i+1), "1", "", 4*i, 0, 0)
             for i in range(2)]
    structure = {"atoms": atoms, "source_sha256": "fixture"}
    params = {"schema": "vacuum-forcefield/1", "source_sha256": "fixture", "bonds": [],
              "sites": [{"atom_id": a.id, "charge_e": q, "sigma_nm": 0.3,
                         "epsilon_kj_mol": 0.5} for a, q in zip(atoms, (0.8, -0.6))]}
    return structure, params


class VacuumProblemTests(unittest.TestCase):
    def test_initial_and_original_contract(self):
        structure, parameters = fixture()
        problem = prepare_vacuum(structure, parameters)
        self.assertEqual(problem.initial_coordinates_nm, (0, 0, 0, 0.4, 0, 0))
        self.assertEqual(problem.initial_report, vacuum_evaluate(structure, parameters))
        self.assertEqual(problem.evaluate_at(problem.initial_coordinates_nm),
                         vacuum_evaluate(structure, parameters))
        energy, grad = problem.objective(problem.initial_coordinates_nm)
        self.assertEqual(energy, problem.initial_report["energy_kj_mol"]["total"])
        self.assertEqual(grad, [-v for row in problem.initial_report["forces_kj_mol_nm"] for v in row])
        self.assertEqual(problem.positions_angstrom(problem.initial_coordinates_nm),
                         problem.initial_report["visualization"]["positions"])

    def test_finite_difference_and_no_input_mutation(self):
        structure, parameters = fixture()
        original = copy.deepcopy(structure)
        problem = prepare_vacuum(structure, parameters)
        xyz = list(problem.initial_coordinates_nm)
        h = 1e-5
        for i, derivative in enumerate(problem.objective(xyz)[1]):
            plus, minus = xyz.copy(), xyz.copy()
            plus[i] += h
            minus[i] -= h
            expected = (problem.objective(plus)[0] - problem.objective(minus)[0]) / (2*h)
            self.assertAlmostEqual(derivative, expected, places=4)
        self.assertEqual(structure, original)
        self.assertEqual(problem.objective(xyz), problem.objective(xyz))

    def test_snapshot_does_not_follow_external_mutations(self):
        structure, parameters = fixture()
        problem = prepare_vacuum(structure, parameters)
        expected = problem.objective(problem.initial_coordinates_nm)
        parameters["sites"][0]["charge_e"] = 1000
        structure["atoms"].clear()
        report = problem.initial_report
        report["forces_kj_mol_nm"].clear()
        self.assertEqual(problem.objective(problem.initial_coordinates_nm), expected)
        self.assertEqual(len(problem.initial_report["forces_kj_mol_nm"]), 2)

    def test_bad_coordinates_fail_closed(self):
        structure, parameters = fixture()
        problem = prepare_vacuum(structure, parameters)
        bad = ((), (0.0,), [0, 0, 0, 0, 0, math.nan],
               [0, 0, 0, 0, 0, math.inf], [0, 0, 0, 0, 0, True], "000000")
        for xyz in bad:
            with self.subTest(xyz=xyz), self.assertRaises(ValueError):
                problem.objective(xyz)
        with self.assertRaises(ValueError):
            problem.objective([0.0]*6)  # overlapping atoms

    def test_forcefield_fail_closed_during_prepare(self):
        structure, parameters = fixture()
        parameters["sites"][1]["atom_id"] = "wrong"
        with self.assertRaises(ValueError):
            prepare_vacuum(structure, parameters)

    def test_explicit_model_preserves_others(self):
        structure, parameters = fixture()
        from dataclasses import replace
        structure["atoms"].append(replace(structure["atoms"][0], id="3", model="2", x=100))
        with self.assertRaises(ValueError):
            prepare_vacuum(structure, parameters)
        problem = prepare_vacuum(structure, parameters, model="1")
        self.assertEqual(problem.model, "1")
        self.assertEqual(len(problem.evaluate_at(problem.initial_coordinates_nm)["forces_kj_mol_nm"]), 2)
        self.assertEqual(structure["atoms"][2].x, 100)


if __name__ == "__main__":
    unittest.main()
