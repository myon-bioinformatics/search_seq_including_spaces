"""Independent finite differences for SSIS explicit angle, torsion, improper forces."""
import copy
from dataclasses import replace
import math
import unittest

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import vacuum_evaluate
from seqlib.vacuum_problem import prepare_vacuum


def fixture():
    # A deliberately nonplanar four-site geometry, in Angstrom.
    coords = [(0., 0., 0.), (1.5, 0., 0.), (2.5, 1., 0.),
              (3.8, 1.2, 1.2)]
    atoms = [Atom(str(i+1), "C", "C", "ALA", "A", str(i+1),
                  "1", "", *point) for i, point in enumerate(coords)]
    structure = {"source_sha256": "angles-fixture", "atoms": atoms}
    parameters = {
        "schema": "vacuum-forcefield/1", "source_sha256": "angles-fixture",
        "sites": [{"atom_id": a.id, "charge_e": 0, "sigma_nm": 0.3,
                   "epsilon_kj_mol": 0} for a in atoms],
        "bonds": [{"atoms": [i, j], "r0_nm": 0.15,
                   "k_kj_mol_nm2": 0} for i, j in ((0,1), (1,2), (2,3), (1,3))],
    }
    return structure, parameters


def numeric_force(problem, coords, atom, axis, h=1e-6):
    plus, minus = list(coords), list(coords)
    plus[3*atom+axis] += h
    minus[3*atom+axis] -= h
    return -(problem.evaluate_at(plus)["energy_kj_mol"]["total"]
             - problem.evaluate_at(minus)["energy_kj_mol"]["total"])/(2*h)


class AngularForces(unittest.TestCase):
    def _validate_term(self, key, spec):
        structure, params = fixture()
        params[key] = [spec]
        original = copy.deepcopy(params)
        problem = prepare_vacuum(structure, params)
        coords = problem.initial_coordinates_nm
        initial = vacuum_evaluate(structure, params)
        self.assertEqual(initial, problem.initial_report)
        self.assertGreaterEqual(initial["energy_kj_mol"][key[:-1] if key == "angles" else
                                                   "torsion" if key == "torsions" else "improper"], 0)
        for atom in range(4):
            for axis in range(3):
                force = initial["forces_kj_mol_nm"][atom][axis]
                expected = numeric_force(problem, coords, atom, axis)
                with self.subTest(term=key, atom=atom, axis=axis):
                    self.assertAlmostEqual(force, expected, delta=2e-4)
        for axis in range(3):
            self.assertAlmostEqual(sum(row[axis] for row in initial["forces_kj_mol_nm"]),
                                   0, delta=2e-10)
        # Aoi's objective is the exact negative of the force.
        self.assertEqual(problem.objective(coords)[1],
                         [-v for row in initial["forces_kj_mol_nm"] for v in row])
        self.assertEqual(params, original)

    def test_harmonic_angle_force(self):
        self._validate_term("angles",
                            {"atoms": [0, 1, 2], "theta0_deg": 110,
                             "k_kj_mol_rad2": 280})

    def test_periodic_proper_torsion_force(self):
        self._validate_term("torsions",
                            {"atoms": [0, 1, 2, 3], "periodicity": 3,
                             "phase_deg": 25, "k_kj_mol": 4})

    def test_harmonic_improper_force(self):
        self._validate_term("impropers",
                            {"atoms": [0, 1, 2, 3], "phi0_deg": 10,
                             "k_kj_mol_rad2": 15})

    def test_combined_terms_reproduce_compiled_path(self):
        s, p = fixture()
        p["angles"] = [{"atoms": [0,1,2], "theta0_deg": 120, "k_kj_mol_rad2": 20},
                       {"atoms": [1,2,3], "theta0_deg": 90, "k_kj_mol_rad2": 30}]
        p["torsions"] = [{"atoms": [0,1,2,3], "periodicity": 2,
                           "phase_deg": 180, "k_kj_mol": 3},
                          {"atoms": [0,1,2,3], "periodicity": 3,
                           "phase_deg": 30, "k_kj_mol": 2}]
        p["impropers"] = [{"atoms": [0,1,2,3], "phi0_deg": 0,
                           "k_kj_mol_rad2": 10}]
        problem = prepare_vacuum(s, p)
        initial = problem.initial_coordinates_nm
        for shift in (0, 0.003, -0.004):
            coords = list(initial)
            coords[8] += shift
            atoms = [replace(atom, x=10*coords[i*3], y=10*coords[i*3+1],
                             z=10*coords[i*3+2]) for i,atom in enumerate(s["atoms"])]
            expected = vacuum_evaluate({**s, "atoms": atoms}, p)
            self.assertEqual(problem.evaluate_at(coords), expected)
            self.assertEqual(problem.objective(coords),
                             (expected["energy_kj_mol"]["total"],
                              [-v for row in expected["forces_kj_mol_nm"] for v in row]))

    def test_angular_benchmark_smoke_with_exact_results(self):
        from scripts.benchmark_vacuum_compiled import benchmark
        result = benchmark(n=8, iterations=6, angular=True)
        self.assertTrue(result["exact_reports_equal"])
        self.assertTrue(result["exact_gradients_equal"])
        self.assertTrue(result["angular"])
        self.assertGreater(result["prepare_ms"], 0)
        self.assertGreater(result["prepared_objective_median_ms"], 0)

    def test_net_torque_conservation(self):
        s, p = fixture()
        p["angles"] = [{"atoms": [0,1,2], "theta0_deg": 105,
                        "k_kj_mol_rad2": 120}]
        p["torsions"] = [{"atoms": [0,1,2,3], "periodicity": 3,
                           "phase_deg": 10, "k_kj_mol": 5}]
        p["impropers"] = [{"atoms": [0,1,2,3], "phi0_deg": 0,
                           "k_kj_mol_rad2": 20}]
        forces = vacuum_evaluate(s,p)["forces_kj_mol_nm"]
        torque = [0.0, 0.0, 0.0]
        for atom, force in zip(s["atoms"], forces):
            x, y, z = atom.x/10, atom.y/10, atom.z/10
            fx, fy, fz = force
            torque[0] += y*fz-z*fy
            torque[1] += z*fx-x*fz
            torque[2] += x*fy-y*fx
        for item in torque:
            self.assertAlmostEqual(item, 0, delta=1e-8)

    def test_invalid_parameters_fail_closed(self):
        invalid = [
            ("angles", {"atoms": [0,1,2], "theta0_deg": 0, "k_kj_mol_rad2": 4}),
            ("angles", {"atoms": [0,2,1], "theta0_deg": 90, "k_kj_mol_rad2": 4}),
            ("angles", {"atoms": [0,1,1], "theta0_deg": 90, "k_kj_mol_rad2": 4}),
            ("angles", {"atoms": [0,1,2], "theta0_deg": math.nan, "k_kj_mol_rad2": 4}),
            ("torsions", {"atoms": [0,1,2,3], "periodicity": True,
                          "phase_deg": 0, "k_kj_mol": 2}),
            ("torsions", {"atoms": [0,1,2,3], "periodicity": 0,
                          "phase_deg": 0, "k_kj_mol": 2}),
            ("torsions", {"atoms": [0,1,2,3], "periodicity": 2,
                          "phase_deg": math.inf, "k_kj_mol": 2}),
            ("impropers", {"atoms": [0,1,2,3], "phi0_deg": 181,
                           "k_kj_mol_rad2": 2}),
            ("impropers", {"atoms": [0,1,2,3], "phi0_deg": 0,
                           "k_kj_mol_rad2": -2}),
        ]
        for key, spec in invalid:
            s, p = fixture()
            p[key] = [spec]
            with self.subTest(key=key, spec=spec), self.assertRaises(ValueError):
                prepare_vacuum(s,p)
        for name, spec in (
            ("angles", {"atoms": [0,1,2], "theta0_deg": 90, "k_kj_mol_rad2": 4}),
            ("torsions", {"atoms": [0,1,2,3], "periodicity": 1,
                          "phase_deg": 0, "k_kj_mol": 2}),
            ("impropers", {"atoms": [0,1,2,3], "phi0_deg": 0, "k_kj_mol_rad2": 2}),
        ):
            s,p=fixture()
            p[name]=[spec, dict(spec)]
            with self.subTest(duplicate=name), self.assertRaisesRegex(ValueError, "duplicate"):
                prepare_vacuum(s,p)

    def test_singular_geometry_is_rejected(self):
        s,p=fixture()
        p["torsions"]=[{"atoms": [0,1,2,3], "periodicity": 1,
                         "phase_deg": 0, "k_kj_mol": 3}]
        # First three sites collinear, dihedral normal undefined.
        s["atoms"][2]=replace(s["atoms"][2], x=3, y=0, z=0)
        with self.assertRaisesRegex(ValueError, "collinear"):
            prepare_vacuum(s,p)
        s,p=fixture()
        p["angles"]=[{"atoms": [0,1,2], "theta0_deg": 90,
                       "k_kj_mol_rad2": 2}]
        s["atoms"][2]=replace(s["atoms"][2], x=3, y=0, z=0)
        with self.assertRaisesRegex(ValueError, "collinear"):
            prepare_vacuum(s,p)


if __name__ == "__main__":
    unittest.main()
