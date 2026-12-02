"""Measure canonical vs prepared SSIS vacuum evaluations, without new deps.

python -S scripts/benchmark_vacuum_compiled.py --atoms 32 --iterations 40 --angular
No speed threshold is enforced: machine/runner timings must be compared.
"""
import argparse
from dataclasses import replace
import math
import json
from statistics import median
from time import perf_counter
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from seqlib.structure_tools import Atom
from seqlib.vacuum_model import vacuum_evaluate
from seqlib.vacuum_problem import prepare_vacuum


def benchmark(n=32, iterations=40, *, angular=False):
    if not 2 <= n <= 128 or not 2 <= iterations <= 1000:
        raise ValueError("atoms 2..128, iterations 2..1000")
    if angular and n < 4:
        raise ValueError("angular benchmark requires at least four atoms")
    atoms = [Atom(str(i+1), "CA", "C", "ALA", "A", str(i+1),
                  "1", "", float(5*i),
                  2*math.sin(0.6*i) if angular else 0.0,
                  2*math.cos(0.6*i) if angular else 0.0)
             for i in range(n)]
    structure = {"atoms": atoms, "source_sha256": "benchmark-fixture"}
    params = {"schema": "vacuum-forcefield/1", "source_sha256": "benchmark-fixture",
              "sites": [{"atom_id": a.id, "charge_e": 0.1 if i%2 else -0.1,
                         "sigma_nm": 0.3, "epsilon_kj_mol": 0.4}
                        for i,a in enumerate(atoms)]}
    if angular:
        params["bonds"] = [{"atoms": [i, i+1], "r0_nm": 0.5,
                            "k_kj_mol_nm2": 20} for i in range(n-1)]
        params["bonds"].append({"atoms": [0, 2], "r0_nm": 1.0,
                                "k_kj_mol_nm2": 0})
        params["angles"] = [{"atoms": [i-1, i, i+1],
                             "theta0_deg": 110, "k_kj_mol_rad2": 80}
                            for i in range(1, n-1)]
        params["torsions"] = [{"atoms": [i, i+1, i+2, i+3],
                               "periodicity": 3, "phase_deg": 30,
                               "k_kj_mol": 2} for i in range(n-3)]
        params["impropers"] = [{"atoms": [0, 2, 1, 3], "phi0_deg": 0,
                                "k_kj_mol_rad2": 20}]
    start = perf_counter()
    problem = prepare_vacuum(structure, params)
    prepare_ms = (perf_counter() - start) * 1000
    initial = list(problem.initial_coordinates_nm)
    baseline, optimized, objectives = [], [], []
    # Pre-build shifted input objects outside timing; measure just evaluation.
    inputs = []
    for i in range(iterations):
        coords = initial.copy()
        coords[3] += (i + 1)*0.00001
        # Reconstruct *every* atom from the same nm trial coordinates as
        # VacuumProblem; retaining source y/z floats makes unlike poses.
        changed_atoms = [
            replace(atom, x=coords[3*k]*10, y=coords[3*k+1]*10,
                    z=coords[3*k+2]*10)
            for k, atom in enumerate(atoms)
        ]
        inputs.append((coords, {**structure, "atoms": changed_atoms}))
    for coords, shifted in inputs:
        start = perf_counter()
        old = vacuum_evaluate(shifted, params)
        baseline.append((perf_counter() - start)*1000)
        start = perf_counter()
        new = problem.evaluate_at(coords)
        optimized.append((perf_counter() - start)*1000)
        start = perf_counter()
        energy, gradient = problem.objective(coords)
        objectives.append((perf_counter() - start)*1000)
        if (energy != old["energy_kj_mol"]["total"] or
                gradient != [-v for row in old["forces_kj_mol_nm"] for v in row]):
            raise AssertionError("compiled objective changed canonical energy/forces")
        if old != new:
            raise AssertionError("compiled vacuum changed canonical energy/force report")
    base_ms, prepared_ms, obj_ms = median(baseline), median(optimized), median(objectives)
    return {"atoms": n, "iterations": iterations, "angular": angular,
            "prepare_ms": prepare_ms,
            "canonical_report_median_ms": base_ms,
            "prepared_report_median_ms": prepared_ms,
            "prepared_objective_median_ms": obj_ms,
            "report_speedup": base_ms / prepared_ms if prepared_ms > 0 else None,
            "objective_speedup": base_ms / obj_ms if obj_ms > 0 else None,
            "exact_reports_equal": True, "exact_gradients_equal": True}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atoms", type=int, default=32)
    parser.add_argument("--iterations", type=int, default=40)
    parser.add_argument("--angular", action="store_true",
                        help="include explicit angle, torsion and improper terms")
    args = parser.parse_args(argv)
    print(json.dumps(benchmark(args.atoms, args.iterations, angular=args.angular), sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
