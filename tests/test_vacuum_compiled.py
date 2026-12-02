"""Compiled SSIS vacuum evaluation must equal the original public evaluator.

Only unittest and the existing standard-library force-field machinery.
"""
import copy
from dataclasses import replace
import itertools
import unittest

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import vacuum_evaluate
from seqlib.vacuum_problem import prepare_vacuum


def sample():
    atoms = [
        Atom(str(i + 1), "CA", "C", "ALA", "A", str(i + 1),
             "1", "", 4.0 * i, float(i % 2), 0.0)
        for i in range(4)
    ]
    structure = {"atoms": atoms, "source_sha256": "compiled-fixture"}
    params = {
        "schema": "vacuum-forcefield/1",
        "source_sha256": "compiled-fixture",
        "sites": [
            {"atom_id": atom.id, "charge_e": (0.2 if i % 2 == 0 else -0.4),
             "sigma_nm": 0.3 + 0.01 * i, "epsilon_kj_mol": 0.5 + 0.2 * i}
            for i, atom in enumerate(atoms)
        ],
        "bonds": [
            {"atoms": [0, 1], "r0_nm": 0.35, "k_kj_mol_nm2": 150},
            {"atoms": [1, 2], "r0_nm": 0.40, "k_kj_mol_nm2": 100}
        ],
        "pair_scales": [{"atoms": [0, 3], "coulomb": 0.5, "lj": 0.25}],
    }
    return structure, params


class CompiledVacuumTests(unittest.TestCase):
    def test_multiple_poses_are_identical_to_canonical_evaluation(self):
        source, params = sample()
        original_source, original_params = copy.deepcopy(source), copy.deepcopy(params)
        compiled = prepare_vacuum(source, params, model="1")
        self.assertEqual(compiled.initial_report,
                         vacuum_evaluate(source, params, model="1"))
        for step in range(16):
            x = list(compiled.initial_coordinates_nm)
            x[3] += 0.001 * (step + 1)
            x[7] += 0.0004 * (step + 1)
            x[11] -= 0.0003 * (step + 1)
            new_atoms = [
                replace(atom, x=10*x[3*i], y=10*x[3*i+1], z=10*x[3*i+2])
                for i, atom in enumerate(source["atoms"])
            ]
            expected = vacuum_evaluate({**source, "atoms": new_atoms}, params, model="1")
            actual = compiled.evaluate_at(x)
            with self.subTest(step=step):
                self.assertEqual(actual, expected)
                self.assertEqual(
                    compiled.objective(x),
                    (expected["energy_kj_mol"]["total"],
                     [-c for row in expected["forces_kj_mol_nm"] for c in row]),
                )
        self.assertEqual(source, original_source)
        self.assertEqual(params, original_params)

    def test_prepared_object_is_isolated_from_mutated_inputs(self):
        source, params = sample()
        problem = prepare_vacuum(source, params)
        x = list(problem.initial_coordinates_nm)
        x[3] += 0.05
        reference = problem.evaluate_at(x)
        source["atoms"].clear()
        params["sites"][0]["charge_e"] = 999
        params["bonds"].clear()
        self.assertEqual(problem.evaluate_at(x), reference)

    def test_bad_or_colliding_trial_is_rejected(self):
        source, params = sample()
        problem = prepare_vacuum(source, params)
        x = list(problem.initial_coordinates_nm)
        x[3:6] = x[0:3]
        with self.assertRaisesRegex(ValueError, "overlapping atom"):
            problem.evaluate_at(x)
        with self.assertRaises(ValueError):
            problem.evaluate_at(x + [0.0])
        with self.assertRaises(ValueError):
            problem.objective(x[:-1])

    def test_benchmark_smoke_validates_both_paths_without_speed_threshold(self):
        from scripts.benchmark_vacuum_compiled import benchmark
        measurements = benchmark(n=10, iterations=6)
        self.assertTrue(measurements["exact_reports_equal"])
        self.assertTrue(measurements["exact_gradients_equal"])
        self.assertGreater(measurements["prepare_ms"], 0)
        for name in ("canonical_report_median_ms", "prepared_report_median_ms",
                     "prepared_objective_median_ms"):
            self.assertGreater(measurements[name], 0)

    def test_multimodel_preserves_selected_model_and_positions(self):
        source, params = sample()
        atom = replace(source["atoms"][0], id="different", model="2", x=200)
        source["atoms"].append(atom)
        problem = prepare_vacuum(source, params, model="1")
        x = list(problem.initial_coordinates_nm)
        x[3] += 0.02
        self.assertEqual(len(problem.evaluate_at(x)["forces_kj_mol_nm"]), 4)
        self.assertEqual(source["atoms"][-1], atom)
        self.assertEqual(problem.model, "1")


if __name__ == "__main__":
    unittest.main()
