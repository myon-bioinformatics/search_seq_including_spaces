"""SSIS-owned multibody reference + numerical-gradient verification tests."""
import copy
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
import unittest

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import vacuum_evaluate
from seqlib.vacuum_problem import prepare_vacuum
from seqlib.vacuum_validation import (
    multibody_radial_reference, verify_vacuum_gradient, verify_vacuum_structure,
)


def structure_and_forcefield(points):
    atoms = [
        Atom(str(i+1), "CA", "C", "ALA", "A", str(i+1),
             "1", "", *point)
        for i, point in enumerate(points)
    ]
    structure = {"atoms": atoms, "source_sha256": "validation-fixture"}
    params = {
        "schema": "vacuum-forcefield/1",
        "source_sha256": "validation-fixture",
        "sites": [
            {"atom_id": str(i+1), "charge_e": 0.05 if i % 2 else -0.05,
             "sigma_nm": 0.30 + i*0.003, "epsilon_kj_mol": 0.2 + i*0.02}
            for i in range(len(points))
        ],
        "bonds": [],
    }
    return structure, params


class MultibodyReferenceTests(unittest.TestCase):
    def test_two_atom_reference_is_ssis_owned(self):
        structure, params = structure_and_forcefield([(0., 0., 0.), (10., 0., 0.)])
        expected = vacuum_evaluate(structure, params)
        actual = multibody_radial_reference(structure, params)
        for component in ("coulomb", "lennard_jones", "total"):
            self.assertAlmostEqual(actual["energy_kj_mol"][component],
                                   expected["energy_kj_mol"][component], delta=1e-10)
        for first, second in zip(actual["forces_kj_mol_nm"],
                                 expected["forces_kj_mol_nm"], strict=True):
            for a, b in zip(first, second, strict=True):
                self.assertAlmostEqual(a, b, delta=1e-10)

    def test_five_atom_bonds_exclusions_scales_and_forces(self):
        structure, params = structure_and_forcefield(
            [(1.5*i, 0.3*(i%2), 0.2*(i%3)) for i in range(5)]
        )
        params["bonds"] = [
            {"atoms": [i, i+1], "r0_nm": 0.145, "k_kj_mol_nm2": 70.0}
            for i in range(4)
        ]
        params["pair_scales"] = [
            {"atoms": [0, 3], "coulomb": 0.5, "lj": 0.25},
        ]
        original = copy.deepcopy(params)
        production = vacuum_evaluate(structure, params)
        reference = multibody_radial_reference(structure, params)
        self.assertEqual(reference["atom_count"], 5)
        self.assertEqual(reference["nonbonded_pair_count"], 3)
        self.assertEqual(reference["excluded_pair_count"], 7)
        for key in ("bond", "coulomb", "lennard_jones", "total"):
            self.assertAlmostEqual(reference["energy_kj_mol"][key],
                                   production["energy_kj_mol"][key], delta=2e-9)
        for actual, expected in zip(reference["forces_kj_mol_nm"],
                                    production["forces_kj_mol_nm"], strict=True):
            for x,y in zip(actual, expected, strict=True):
                self.assertAlmostEqual(x, y, delta=2e-8)
        self.assertEqual(params, original)

    def test_radial_reference_refuses_omitted_angular_terms(self):
        structure, params = structure_and_forcefield(
            [(0., 0., 0.), (1.5, 0., 0.), (2.5, 1., 0.)]
        )
        params["bonds"] = [
            {"atoms": [i, i+1], "r0_nm": 0.15, "k_kj_mol_nm2": 10.}
            for i in range(2)
        ]
        params["angles"] = [{"atoms": [0,1,2], "theta0_deg": 100,
                             "k_kj_mol_rad2": 50}]
        with self.assertRaisesRegex(ValueError, "no angular"):
            multibody_radial_reference(structure, params)
        self.assertTrue(verify_vacuum_structure(structure, params)["passed"])


class NumericalGradientTests(unittest.TestCase):
    def test_full_multibody_angular_gradient_and_selected_coordinates(self):
        structure, params = structure_and_forcefield(
            [(0.,0.,0.), (1.5,0.,0.), (2.5,1.,0.), (3.8,1.2,1.2)]
        )
        params["bonds"] = [
            {"atoms": [i,j], "r0_nm": 0.15, "k_kj_mol_nm2": 20}
            for i,j in ((0,1),(1,2),(2,3),(1,3))
        ]
        params["angles"] = [
            {"atoms": [0,1,2], "theta0_deg": 110, "k_kj_mol_rad2": 80}
        ]
        params["torsions"] = [
            {"atoms": [0,1,2,3], "periodicity": 3,
             "phase_deg": 20, "k_kj_mol": 3}
        ]
        params["impropers"] = [
            {"atoms": [0,1,2,3], "phi0_deg": 0, "k_kj_mol_rad2": 5}
        ]
        compiled = prepare_vacuum(structure, params)
        original = copy.deepcopy(structure)
        full = verify_vacuum_gradient(compiled)
        self.assertTrue(full["passed"], full)
        self.assertEqual(full["coordinates_checked"], 12)
        self.assertLess(full["maximum_absolute_error_kj_mol_nm"], 2e-4)
        spot = verify_vacuum_structure(structure, params, indices=[0, 5, 11])
        self.assertTrue(spot["passed"], spot)
        self.assertEqual([r["index"] for r in spot["results"]], [0, 5, 11])
        self.assertEqual(structure, original)

    def test_multibody_with_nonbonded_and_bonds(self):
        structure, params = structure_and_forcefield(
            [(1.5*i, 0.2*(i%2), 0.1*(i%3)) for i in range(6)]
        )
        params["bonds"] = [
            {"atoms": [i, i+1], "r0_nm": 0.15, "k_kj_mol_nm2": 30}
            for i in range(5)
        ]
        report = verify_vacuum_structure(structure, params)
        self.assertTrue(report["passed"], report)
        self.assertEqual(report["atom_count"], 6)
        self.assertEqual(report["coordinates_checked"], 18)

    def test_wrong_derivative_is_reported_not_silently_accepted(self):
        class DeliberatelyWrong:
            initial_coordinates_nm = (0.3,0.,0.)
            def objective(self, coordinates):
                return coordinates[0]**2, [0.,0.,0.]
            def evaluate_at(self, coordinates):
                return {"energy_kj_mol": {"total": coordinates[0]**2}}
        report = verify_vacuum_gradient(DeliberatelyWrong(), indices=[0])
        self.assertFalse(report["passed"])
        self.assertEqual(report["coordinates_checked"], 1)
        self.assertFalse(report["results"][0]["passed"])

    def test_invalid_and_singular_perturbations_fail_closed(self):
        structure, params = structure_and_forcefield([(0.,0.,0.),(10.,0.,0.)])
        problem = prepare_vacuum(structure, params)
        invalid = [
            {"step_nm": 0}, {"step_nm": True}, {"step_nm": math.nan},
            {"step_nm": 0.1}, {"abs_tol": -1}, {"rel_tol": math.inf},
            {"indices": []}, {"indices": [0,0]}, {"indices": [True]},
            {"indices": [6]}, {"indices": ["x"]},
            {"coordinates_nm": (0., 0.)},
        ]
        for options in invalid:
            with self.subTest(options=options), self.assertRaises(ValueError):
                verify_vacuum_gradient(problem, **options)
        # A perturbed coordinate reaching the forbidden overlap region must
        # propagate failure rather than suppressing the bad sample.
        near = list(problem.initial_coordinates_nm)
        near[3] = 1e-6
        with self.assertRaises(ValueError):
            verify_vacuum_gradient(problem, near, step_nm=1e-6)

    def test_cli_gradient_verification(self):
        repo = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pdb = root / "two.pdb"
            params = root / "ff.json"
            pdb.write_text(
                "ATOM      1   CA ALA A   1       0.000   0.000   0.000  1.00 10.00           C\n"
                "ATOM      2   CA ALA A   2       5.000   0.000   0.000  1.00 10.00           C\n",
                encoding="utf-8",
            )
            _structure, data = structure_and_forcefield([(0.,0.,0.),(5.,0.,0.)])
            data.pop("source_sha256")
            params.write_text(json.dumps(data), encoding="utf-8")
            result = subprocess.run(
                [sys.executable, "-S", str(repo / "ssis.py"), "vacuum", str(pdb),
                 "--input-format", "pdb", "--parameters", str(params),
                 "--verify-gradient"],
                cwd=repo, capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(result.stdout)
            self.assertEqual(report["schema"], "vacuum-validated-evaluation/1")
            self.assertTrue(report["gradient_validation"]["passed"])
            self.assertEqual(report["gradient_validation"]["coordinates_checked"], 6)


if __name__ == "__main__":
    unittest.main()
