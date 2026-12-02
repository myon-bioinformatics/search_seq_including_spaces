"""Independent closed-form two-site vacuum reference (stdlib only).

An oracle for verification, NOT a replacement for vacuum_evaluate() and NOT
a general optimizer. Accepts exactly two explicit, unbonded force-field
sites. Distances are nm, energies kJ/mol and radial derivatives kJ/mol/nm.
"""
import math

from .vacuum_model import K_COULOMB


def _number(value, label, *, positive=False, nonnegative=False):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{label} must be finite")
    value = float(value)
    if (positive and value <= 0) or (nonnegative and value < 0):
        raise ValueError(f"{label} is out of range")
    return value


def _sites(sites):
    if type(sites) not in (tuple, list) or len(sites) != 2:
        raise ValueError("exactly two explicit parameter sites are required")
    parsed = []
    for index, site in enumerate(sites):
        if type(site) is not dict:
            raise ValueError(f"site {index} must be an object")
        parsed.append((
            _number(site.get("charge_e"), f"site {index} charge_e"),
            _number(site.get("sigma_nm"), f"site {index} sigma_nm", positive=True),
            _number(site.get("epsilon_kj_mol"), f"site {index} epsilon_kj_mol",
                    nonnegative=True),
        ))
    return parsed


def isolated_pair_reference(distance_nm, sites, *, coulomb_scale=1.0, lj_scale=1.0):
    """Return an independently evaluated Coulomb + 12-6 LJ radial oracle.

    There is no PDB, bonded topology, cutoff, PBC, implicit pair exclusion
    or invented charge. Scales must both be in [0,1]. For a pair at x0 < x1,
    the x force on atom 0 is dE/dr and that on atom 1 is -dE/dr.
    Unlike the production Cartesian force kernel, this directly differentiates
    scalar E(r) and never calls vacuum_evaluate or its internal pair kernel.
    """
    distance = _number(distance_nm, "distance_nm", positive=True)
    if distance < 1e-6:
        raise ValueError("distance_nm is below the vacuum overlap limit")
    cscale = _number(coulomb_scale, "coulomb_scale", nonnegative=True)
    lscale = _number(lj_scale, "lj_scale", nonnegative=True)
    if cscale > 1 or lscale > 1:
        raise ValueError("pair scales must be in [0,1]")
    (q0, sigma0, eps0), (q1, sigma1, eps1) = _sites(sites)
    try:
        coulomb = (cscale*K_COULOMB*q0*q1)/distance
        sigma = (sigma0+sigma1)*0.5
        epsilon = math.sqrt(eps0*eps1)
        sr6 = (sigma/distance)**6
        sr12 = sr6*sr6
        lj = lscale*4*epsilon*(sr12-sr6)
        # Independent analytic derivative of E_coulomb + E_LJ.
        derivative = (-cscale*K_COULOMB*q0*q1 / (distance*distance)
                      + lscale*24*epsilon*(sr6-2*sr12)/distance)
        total = math.fsum((coulomb, lj))
    except (OverflowError, ValueError, ZeroDivisionError) as error:
        raise ValueError("nonfinite pair energy or derivative") from error
    if not all(math.isfinite(v) for v in (coulomb, lj, derivative, total)):
        raise ValueError("nonfinite pair energy or derivative")
    return {
        "schema": "vacuum-pair-reference/1",
        "distance_nm": distance,
        "energy_kj_mol": {"coulomb": coulomb, "lennard_jones": lj, "total": total},
        "denergy_dr_kj_mol_nm": derivative,
    }


def isolated_pair_energy_bounds(sites, lower_nm, upper_nm, *,
                                coulomb_scale=1.0, lj_scale=1.0):
    """Analytic componentwise energy envelope for a closed distance interval.

    The Coulomb term is monotone in radius. The LJ term has its minimum
    at 2**(1/6)*sigma and has no interior maximum. Summing independent
    component extrema gives an envelope, not necessarily the exact
    extrema of the total. Ordinary floating-point values are not
    certified outward-rounded intervals. This is not an optimizer.
    """
    low = _number(lower_nm, "lower_nm", positive=True)
    high = _number(upper_nm, "upper_nm", positive=True)
    if low > high:
        raise ValueError("lower_nm must not exceed upper_nm")
    first = isolated_pair_reference(low, sites, coulomb_scale=coulomb_scale,
                                    lj_scale=lj_scale)["energy_kj_mol"]
    last = isolated_pair_reference(high, sites, coulomb_scale=coulomb_scale,
                                   lj_scale=lj_scale)["energy_kj_mol"]
    (_, sigma0, eps0), (_, sigma1, eps1) = _sites(sites)
    sigma = (sigma0+sigma1)*0.5
    epsilon = math.sqrt(eps0*eps1)
    radius = 2**(1/6)*sigma
    if not math.isfinite(radius):
        raise ValueError("nonfinite LJ minimum distance")
    coulomb = [min(first["coulomb"], last["coulomb"]),
               max(first["coulomb"], last["coulomb"])]
    lj = [min(first["lennard_jones"], last["lennard_jones"]),
          max(first["lennard_jones"], last["lennard_jones"])]
    if low <= radius <= high:
        lj[0] = min(lj[0], -lj_scale*epsilon)
    try:
        total = [math.fsum((coulomb[i], lj[i])) for i in (0, 1)]
    except (OverflowError, ValueError) as error:
        raise ValueError("nonfinite energy envelope") from error
    if not all(math.isfinite(value) for pair in (coulomb, lj, total) for value in pair):
        raise ValueError("nonfinite energy envelope")
    return {
        "schema": "vacuum-pair-energy-envelope/1",
        "distance_nm": {"lower": low, "upper": high},
        "energy_kj_mol": {key: {"lower": pair[0], "upper": pair[1]}
                          for key, pair in (("coulomb", coulomb), ("lennard_jones", lj),
                                            ("total", total))},
        "method": "sum_of_component_extrema",
        "rounding": "ordinary_float_not_certified",
    }


def bracketed_pair_minimum(sites, lower_nm, upper_nm, *, iterations=60,
                           coulomb_scale=1.0, lj_scale=1.0):
    """Find the isolated-pair force-balance root in an *explicit* bracket.

    This bounded bisection of the CLOSED-FORM derivative is a reference
    check for a two-site minimum, not a molecular minimizer. Require
    dE/dr < 0 at lower and > 0 at upper to avoid pretending every
    stationary point is a minimum. It cannot search for a bracket.
    """
    low = _number(lower_nm, "lower_nm", positive=True)
    high = _number(upper_nm, "upper_nm", positive=True)
    if low >= high:
        raise ValueError("lower_nm must be less than upper_nm")
    if type(iterations) is not int or not 1 <= iterations <= 256:
        raise ValueError("iterations must be in [1,256]")
    def derivative(distance):
        return isolated_pair_reference(distance, sites, coulomb_scale=coulomb_scale,
                                       lj_scale=lj_scale)["denergy_dr_kj_mol_nm"]
    if not derivative(low) < 0 < derivative(high):
        raise ValueError("bracket must enclose a negative-to-positive radial slope")
    for _ in range(iterations):
        middle = (low+high)*0.5
        if derivative(middle) > 0:
            high = middle
        else:
            low = middle
    return (low+high)*0.5
