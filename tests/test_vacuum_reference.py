"""Reference oracle tests are independent of the SSIS Cartesian force kernel."""
import copy
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from seqlib.structure_tools import Atom
from seqlib.vacuum_model import K_COULOMB, vacuum_evaluate
from seqlib.vacuum_reference import isolated_pair_reference, bracketed_pair_minimum

ROOT = Path(__file__).resolve().parents[1]


def sites(q0=0.05, q1=-0.05, epsilon=0.2, sigma=0.3):
    return [
        {"atom_id": "1", "charge_e": q0, "sigma_nm": sigma,
         "epsilon_kj_mol": epsilon},
        {"atom_id": "2", "charge_e": q1, "sigma_nm": sigma,
         "epsilon_kj_mol": epsilon},
    ]


def physical_pair(distance_nm, site_params, *, scales=None):
    atoms = [Atom(str(i + 1), "CA", "C", "ALA", "A", str(i + 1),
                  "1", "", i*10*distance_nm, 0, 0)
             for i in range(2)]
    structure = {"atoms": atoms, "source_sha256": "pair-oracle-fixture"}
    parameters = {"schema": "vacuum-forcefield/1", "bonds": [],
                  "sites": site_params, "source_sha256": "pair-oracle-fixture"}
    if scales:
        parameters["pair_scales"] = [
            {"atoms": [0, 1], "coulomb": scales[0], "lj": scales[1]}
        ]
    return vacuum_evaluate(structure, parameters)


class PairReferenceTests(unittest.TestCase):
    def test_known_coulomb_and_lennard_jones_limits(self):
        same = isolated_pair_reference(1.0, sites(1.0, 1.0, epsilon=0))
        self.assertAlmostEqual(same["energy_kj_mol"]["total"], K_COULOMB)
        self.assertAlmostEqual(same["denergy_dr_kj_mol_nm"], -K_COULOMB)
        opposite = isolated_pair_reference(1.0, sites(1.0, -1.0, epsilon=0))
        self.assertAlmostEqual(opposite["energy_kj_mol"]["total"], -K_COULOMB)
        self.assertAlmostEqual(opposite["denergy_dr_kj_mol_nm"], K_COULOMB)
        lj = isolated_pair_reference(0.3, sites(0, 0, epsilon=1))
        self.assertAlmostEqual(lj["energy_kj_mol"]["total"], 0)
        self.assertAlmostEqual(lj["denergy_dr_kj_mol_nm"], -80)

    def test_cartesian_forces_match_independent_radial_derivative(self):
        for radius in (0.30, 0.35, 0.4, 1.0):
            for cscale, lscale in ((1,1), (0,1), (1,0), (0.5,0.25)):
                site_params = sites()
                expected = isolated_pair_reference(
                    radius, site_params, coulomb_scale=cscale, lj_scale=lscale
                )
                measured = physical_pair(radius, site_params, scales=(cscale, lscale))
                with self.subTest(distance=radius, scales=(cscale, lscale)):
                    for term in ("coulomb", "lennard_jones", "total"):
                        self.assertAlmostEqual(
                            expected["energy_kj_mol"][term],
                            measured["energy_kj_mol"][term], delta=1e-9
                        )
                    derivative = expected["denergy_dr_kj_mol_nm"]
                    self.assertAlmostEqual(
                        measured["forces_kj_mol_nm"][0][0], derivative, delta=1e-8
                    )
                    self.assertAlmostEqual(
                        measured["forces_kj_mol_nm"][1][0], -derivative, delta=1e-8
                    )

    def test_closed_form_derivative_against_finite_difference(self):
        pair_sites = sites()
        for r in (0.31, 0.35, 0.4, 0.7):
            h = 1e-6
            plus = isolated_pair_reference(r+h, pair_sites)["energy_kj_mol"]["total"]
            minus = isolated_pair_reference(r-h, pair_sites)["energy_kj_mol"]["total"]
            derivative = isolated_pair_reference(r, pair_sites)["denergy_dr_kj_mol_nm"]
            self.assertAlmostEqual(derivative, (plus-minus)/(2*h), delta=3e-6)

    def test_explicit_bracketed_minimum_not_general_optimization(self):
        pair_sites = sites()
        r = bracketed_pair_minimum(pair_sites, 0.30, 0.40)
        self.assertTrue(0.30 < r < 0.40)
        self.assertLess(abs(isolated_pair_reference(r, pair_sites)["denergy_dr_kj_mol_nm"]), 1e-8)
        self.assertLess(isolated_pair_reference(r, pair_sites)["energy_kj_mol"]["total"],
                        isolated_pair_reference(0.30, pair_sites)["energy_kj_mol"]["total"])
        with self.assertRaisesRegex(ValueError, "bracket"):
            bracketed_pair_minimum(pair_sites, 0.5, 0.8)
        with self.assertRaises(ValueError):
            bracketed_pair_minimum(pair_sites, 0.4, 0.3)
        with self.assertRaises(ValueError):
            bracketed_pair_minimum(pair_sites, 0.3, 0.4, iterations=True)
        with self.assertRaises(ValueError):
            bracketed_pair_minimum(pair_sites, 0.3, 0.4, iterations=0)

    def test_fail_closed_and_snapshot_input_unchanged(self):
        expected = sites()
        snapshot = copy.deepcopy(expected)
        for bad in (
            (0, expected, {}),
            (-1, expected, {}),
            (math.nan, expected, {}),
            (1e-7, expected, {}),
            (1.0, expected[:1], {}),
            (1.0, [expected[0], {}], {}),
            (1.0, [expected[0], {**expected[1], "sigma_nm": 0}], {}),
            (1.0, [expected[0], {**expected[1], "epsilon_kj_mol": -1}], {}),
            (1.0, expected, {"coulomb_scale": 1.1}),
            (1.0, expected, {"lj_scale": math.inf}),
            (1.0, expected, {"coulomb_scale": True}),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                isolated_pair_reference(bad[0], bad[1], **bad[2])
        self.assertEqual(isolated_pair_reference(0.4, expected),
                         isolated_pair_reference(0.4, expected))
        self.assertEqual(snapshot, expected)

    def test_cli_is_available_without_site_packages(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "ff.json"
            path.write_text(json.dumps({
                "schema": "vacuum-forcefield/1",
                "sites": sites(),
                "bonds": []
            }), encoding="utf-8")
            command = [sys.executable, "-S", str(ROOT / "ssis.py"), "pair-reference",
                       "--parameters", str(path), "--distance-nm", "1"]
            result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(result.stdout)
            self.assertAlmostEqual(report["energy_kj_mol"]["total"],
                                   isolated_pair_reference(1, sites())["energy_kj_mol"]["total"])
            bracket = subprocess.run(command + ["--bracket-nm", "0.3", "0.4"],
                                     cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(bracket.returncode, 0, bracket.stderr)
            self.assertTrue(0.3 < json.loads(bracket.stdout)["minimum_distance_nm"] < 0.4)
            path.write_text(json.dumps({
                "schema": "vacuum-forcefield/1",
                "sites": sites(),
                "bonds": [{"atoms": [0, 1], "r0_nm": 0.3,
                           "k_kj_mol_nm2": 1}]
            }), encoding="utf-8")
            failure = subprocess.run(command, cwd=ROOT, capture_output=True, text=True)
            self.assertEqual(failure.returncode, 2)
            self.assertIn("isolated", failure.stderr)
            self.assertFalse(failure.stdout)


if __name__ == "__main__":
    unittest.main()
