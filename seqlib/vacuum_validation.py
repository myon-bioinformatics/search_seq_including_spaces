"""SSIS-owned numerical-gradient verification for any prepared vacuum model.

This checks the analytic gradients produced by the SSIS force field against
independent central differences of the *full report's* energy, instead of
trusting the optimizer-facing objective's shared force kernel. It neither
minimizes a structure nor estimates any force-field parameters.
"""
import math


def _finite(value, name, *, positive=False, nonnegative=False):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    if positive and value <= 0 or nonnegative and value < 0:
        raise ValueError(f"{name} is out of range")
    return float(value)


def verify_vacuum_gradient(problem, coordinates_nm=None, *, step_nm=1e-6,
                           abs_tol=2e-4, rel_tol=1e-5, indices=None):
    """Verify selected flat Cartesian derivatives for a prepared SSIS model.

    `problem` is created by `prepare_vacuum`; inputs and outputs use nm
    and kJ/mol. No coordinates are modified in place. If `indices` is None,
    check every xyz component (up to 768 for a 256-atom problem). Explicit
    indices are zero-based *flat coordinate indices*, not atom identifiers.
    Out-of-domain perturbations are rejected, never silently skipped.
    `passed=False` is returned for a finite but wrong derivative; invalid
    inputs and singular perturbed structures raise ValueError.
    """
    h = _finite(step_nm, "step_nm", positive=True)
    if not 1e-10 <= h <= 1e-2:
        raise ValueError("step_nm must be within [1e-10, 1e-2]")
    atol = _finite(abs_tol, "abs_tol", nonnegative=True)
    rtol = _finite(rel_tol, "rel_tol", nonnegative=True)
    source = problem.initial_coordinates_nm if coordinates_nm is None else coordinates_nm
    if type(source) not in (list, tuple) or not 1 <= len(source) <= 768:
        raise ValueError("expected 1..768 flat Cartesian coordinates")
    if len(source) % 3:
        raise ValueError("coordinate count must be divisible by three")
    coords = tuple(_finite(v, f"coordinates_nm[{i}]") for i, v in enumerate(source))
    if indices is None:
        selected = tuple(range(len(coords)))
    else:
        if type(indices) not in (list, tuple) or not indices:
            raise ValueError("indices must be a nonempty list or tuple")
        if any(type(i) is not int or not 0 <= i < len(coords) for i in indices):
            raise ValueError("indices contain invalid coordinate indices")
        if len(set(indices)) != len(indices):
            raise ValueError("duplicate coordinate index")
        selected = tuple(indices)
    energy, gradient = problem.objective(coords)
    if type(gradient) not in (list, tuple) or len(gradient) != len(coords):
        raise ValueError("analytic gradient length does not match positions")
    analytic = tuple(_finite(v, f"analytic[{i}]") for i, v in enumerate(gradient))
    energy = _finite(energy, "energy")
    report = problem.evaluate_at(coords)
    if not isinstance(report, dict) or not isinstance(report.get("energy_kj_mol"), dict):
        raise ValueError("missing independent full SSIS energy report")
    report_energy = _finite(report["energy_kj_mol"].get("total"), "full report energy")
    if not math.isclose(energy, report_energy, rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError("objective energy differs from full SSIS report")
    measured = []
    passed = True
    for index in selected:
        low, high = list(coords), list(coords)
        low[index] -= h
        high[index] += h
        minus = _finite(problem.evaluate_at(low)["energy_kj_mol"]["total"],
                        f"energy_minus[{index}]")
        plus = _finite(problem.evaluate_at(high)["energy_kj_mol"]["total"],
                       f"energy_plus[{index}]")
        numerical = (plus-minus)/(2*h)
        if not math.isfinite(numerical):
            raise ValueError("nonfinite numerical gradient")
        difference = abs(numerical-analytic[index])
        threshold = atol+rtol*max(abs(numerical), abs(analytic[index]))
        ok = difference <= threshold
        passed = passed and ok
        measured.append({
            "index": index,
            "analytic_kj_mol_nm": analytic[index],
            "numerical_kj_mol_nm": numerical,
            "absolute_error_kj_mol_nm": difference,
            "threshold_kj_mol_nm": threshold,
            "passed": ok,
        })
    return {
        "schema": "vacuum-gradient-verification/1",
        "passed": passed,
        "coordinates_checked": len(selected),
        "atom_count": len(coords)//3,
        "step_nm": h,
        "abs_tol_kj_mol_nm": atol,
        "rel_tol": rtol,
        "maximum_absolute_error_kj_mol_nm": max(row["absolute_error_kj_mol_nm"]
                                                 for row in measured),
        "results": measured,
    }


def verify_vacuum_structure(structure, parameters, *, model=None, coordinates_nm=None,
                            step_nm=1e-6, abs_tol=2e-4, rel_tol=1e-5, indices=None):
    """Prepare and check a physical SSIS model in one call (no optimizer)."""
    from .vacuum_problem import prepare_vacuum
    problem = prepare_vacuum(structure, parameters, model=model)
    return verify_vacuum_gradient(problem, coordinates_nm, step_nm=step_nm,
                                  abs_tol=abs_tol, rel_tol=rel_tol, indices=indices)
