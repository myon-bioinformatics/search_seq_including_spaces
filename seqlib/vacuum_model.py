"""Vacuum fixed-charge Coulomb / 12-6 LJ / harmonic bonds.

Uses parse_structure() coordinates; does not infer a 3D fold from sequence.
Coordinates in Angstrom, energies kJ/mol and forces kJ/(mol nm).
"""
import hashlib
import itertools
import json
import math

K_COULOMB = 138.935458
MAX_ATOMS = 256


def _finite(value, label, minimum=None):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"{label}: expected a finite number")
    if minimum is not None and value < minimum:
        raise ValueError(f"{label}: must be >= {minimum}")
    return float(value)


def _pair(raw, size, label):
    if (not isinstance(raw, list) or len(raw) != 2 or
            any(type(v) is not int or v < 0 or v >= size for v in raw) or raw[0] == raw[1]):
        raise ValueError(f"{label}: expected two distinct zero-based atom indices")
    return tuple(sorted(raw))


def _prepare_model(structure, params, *, model=None):
    """Validate one model and compile parameters/topology for reuse.

    Returns the original atom objects and independent numeric/topology terms.
    This is the one canonical validation path for both evaluation modes.
    """
    if not isinstance(params, dict) or params.get("schema") != "vacuum-forcefield/1":
        raise ValueError("expected vacuum-forcefield/1 parameters")
    if not isinstance(structure, dict) or not isinstance(structure.get("atoms"), list):
        raise ValueError("structure must come from parse_structure")
    all_atoms = structure["atoms"]
    models = sorted({a.model for a in all_atoms})
    if model is None:
        if len(models) != 1:
            raise ValueError("select a single coordinate model")
        model = models[0]
    elif model not in models:
        raise ValueError("unknown coordinate model")
    atoms = [a for a in all_atoms if a.model == model]
    n = len(atoms)
    if not 1 <= n <= MAX_ATOMS:
        raise ValueError(f"model must have 1..{MAX_ATOMS} atoms")
    if any(a.altloc for a in atoms) or len({a.id for a in atoms}) != n:
        raise ValueError("alternate-location atoms or duplicate atom IDs require resolution")
    if "source_sha256" in params and params["source_sha256"] != structure.get("source_sha256"):
        raise ValueError("forcefield source SHA mismatch")
    sites = params.get("sites")
    if not isinstance(sites, list) or len(sites) != n:
        raise ValueError("one explicit parameter site per atom is required")
    charges, sigmas, epsilons = [], [], []
    for index, (a, p) in enumerate(zip(atoms, sites)):
        if not isinstance(p, dict) or p.get("atom_id") != a.id:
            raise ValueError(f"site {index} atom_id mismatch")
        charges.append(_finite(p.get("charge_e"), "charge_e"))
        sigma = _finite(p.get("sigma_nm"), "sigma_nm", 0)
        if sigma == 0:
            raise ValueError("sigma_nm must be positive")
        sigmas.append(sigma)
        epsilons.append(_finite(p.get("epsilon_kj_mol"), "epsilon_kj_mol", 0))
    xyz = [(a.x / 10, a.y / 10, a.z / 10) for a in atoms]
    if not all(math.isfinite(v) for xyz_i in xyz for v in xyz_i):
        raise ValueError("coordinates must be finite")
    raw_bonds = params.get("bonds", [])
    raw_scales = params.get("pair_scales", [])
    if not isinstance(raw_bonds, list) or not isinstance(raw_scales, list):
        raise ValueError("bonds and pair_scales must be lists")
    bonds = {}
    neighbors = [set() for _ in atoms]
    for b in raw_bonds:
        if not isinstance(b, dict):
            raise ValueError("bond must be an object")
        i, j = pair = _pair(b.get("atoms"), n, "bond")
        if pair in bonds:
            raise ValueError("duplicate bond")
        r0 = _finite(b.get("r0_nm"), "r0_nm", 0)
        if r0 == 0:
            raise ValueError("r0_nm must be positive")
        bonds[pair] = (r0, _finite(b.get("k_kj_mol_nm2"), "k_kj_mol_nm2", 0))
        neighbors[i].add(j)
        neighbors[j].add(i)
    exclusions = set(bonds)
    for group in neighbors:
        exclusions.update(itertools.combinations(sorted(group), 2))
    scales = {}
    for spec in raw_scales:
        if not isinstance(spec, dict):
            raise ValueError("pair scale must be an object")
        pair = _pair(spec.get("atoms"), n, "pair_scales")
        if pair in exclusions or pair in scales:
            raise ValueError("duplicate pair scale or excluded pair")
        c = _finite(spec.get("coulomb"), "coulomb scale", 0)
        v = _finite(spec.get("lj"), "LJ scale", 0)
        if c > 1 or v > 1:
            raise ValueError("pair scales must be within [0,1]")
        scales[pair] = (c, v)
    return model, atoms, xyz, charges, sigmas, epsilons, bonds, exclusions, scales


def _evaluate_interactions(xyz, charges, sigmas, epsilons, bonds, exclusions, scales):
    """Canonical Coulomb/LJ/bond energy and analytic force kernel.

    All xyz are nm; all forces are kJ/(mol nm). Input topology is prevalidated.
    """
    energies = {"bond": 0.0, "coulomb": 0.0, "lennard_jones": 0.0}
    forces = [[0.0, 0.0, 0.0] for _ in xyz]

    def delta_distance(i, j):
        delta = [a - b for a, b in zip(xyz[i], xyz[j])]
        r = math.sqrt(sum(v*v for v in delta))
        if r < 1e-6:
            raise ValueError(f"overlapping atom pair {i},{j}")
        return delta, r

    def add_force(i, j, delta, distance, magnitude):
        for axis, d in enumerate(delta):
            f = magnitude*d/distance
            forces[i][axis] += f
            forces[j][axis] -= f

    for (i, j), (r0, k) in sorted(bonds.items()):
        delta, r = delta_distance(i, j)
        stretch = r - r0
        energies["bond"] += 0.5*k*stretch*stretch
        add_force(i, j, delta, r, -k*stretch)
    pair_count = 0
    for i, j in itertools.combinations(range(len(xyz)), 2):
        if (i, j) in exclusions:
            continue
        delta, r = delta_distance(i, j)
        cscale, lscale = scales.get((i, j), (1.0, 1.0))
        coulomb = cscale*K_COULOMB*charges[i]*charges[j]/r
        eps = math.sqrt(epsilons[i]*epsilons[j])
        sigma = (sigmas[i]+sigmas[j])/2
        sr6 = (sigma/r)**6
        sr12 = sr6*sr6
        lj = lscale*4*eps*(sr12-sr6)
        energies["coulomb"] += coulomb
        energies["lennard_jones"] += lj
        add_force(i, j, delta, r, coulomb/r + lscale*24*eps*(2*sr12-sr6)/r)
        pair_count += 1
    total = math.fsum(energies.values())
    if not math.isfinite(total) or any(not math.isfinite(v) for xyz_f in forces for v in xyz_f):
        raise ValueError("nonfinite force or energy")
    return energies, forces, pair_count


def vacuum_evaluate(structure, params, *, model=None):
    """Return deterministic single-point energy, forces, and 3D graph payload.

    Excludes 1-2 and 1-3 nonbonded pairs. All other pairs are included
    unless explicitly scaled using pair_scales. No cutoff or PBC.
    """
    model, atoms, xyz, charges, sigmas, epsilons, bonds, exclusions, scales = (
        _prepare_model(structure, params, model=model)
    )
    n = len(atoms)
    energies, forces, pair_count = _evaluate_interactions(
        xyz, charges, sigmas, epsilons, bonds, exclusions, scales
    )
    total = math.fsum(energies.values())
    nodes = [f"a{i}" for i in range(n)]
    graph = {
        "nodes": nodes, "edges": [[nodes[i], nodes[j]] for i,j in sorted(bonds)],
        "values": charges,
        "positions": {nodes[i]: [a.x, a.y, a.z] for i,a in enumerate(atoms)},
        "labels": {nodes[i]: f"{a.chain}/{a.residue}{a.residue_id}/{a.name}" for i,a in enumerate(atoms)},
        "coordinate_unit": "angstrom",
    }
    return {
        "schema": "vacuum-evaluation/1", "model": model,
        "source_sha256": structure.get("source_sha256"),
        "parameters_sha256": hashlib.sha256(json.dumps(params, sort_keys=True, allow_nan=False,
                                  separators=(",", ":")).encode()).hexdigest(),
        "atom_count": n, "nonbonded_pair_count": pair_count,
        "excluded_pair_count": len(exclusions),
        "energy_kj_mol": {**energies, "total": total},
        "forces_kj_mol_nm": forces,
        "assumptions": {
            "boundary": "nonperiodic vacuum", "relative_permittivity": 1,
            "nonbonded": "full Coulomb + Lorentz-Berthelot 12-6 Lennard-Jones",
            "excluded": "1-2 and 1-3", "cutoff": None,
            "limitations": "single point only; no angle, torsion, polarization, solvation, folding or MD",
        }, "visualization": graph,
    }
