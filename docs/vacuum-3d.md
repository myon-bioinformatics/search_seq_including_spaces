# Vacuum 3D mechanics: single-point baseline

SSIS owns the chemical **energy and force** calculation. This feature
evaluates a known 3D PDB/mmCIF structure under an explicit vacuum force
field. It does **not** generate a correct structure from sequence alone.

## Use

~~~sh
python -S ssis.py vacuum molecule.pdb --input-format pdb --parameters forcefield.json
python -S -m unittest discover -s tests -p test_vacuum_model.py -v
~~~

The forcefield JSON must contain exactly one parameter site for each atom in
the selected coordinate model, in input record order. For an illustrative
*two-point test system* (not a validated protein force field):

~~~json
{
  "schema": "vacuum-forcefield/1",
  "sites": [
    {"atom_id": "1", "charge_e": 1, "sigma_nm": 0.3, "epsilon_kj_mol": 0},
    {"atom_id": "2", "charge_e": -1, "sigma_nm": 0.3, "epsilon_kj_mol": 0}
  ],
  "bonds": []
}
~~~

For actual molecules, obtain **partial charges, protonation, atom typing,
equilibrium distances, bonded topology and 1-4 pair scaling** from a
consistent parameterized force field. The sequence charge proxies in
protein/features.py and seqlib/protein_ionization.py must not be silently
substituted for atom-level force-field charges.

Bond entries have fields:
~~~json
{"atoms": [0, 1], "r0_nm": 0.15, "k_kj_mol_nm2": 1000}
~~~
Optional scales for non-excluded atom pairs are:
~~~json
{"atoms": [0, 3], "coulomb": 0.5, "lj": 0.5}
~~~
Array indices are zero-based. The optional source_sha256 in the parameters
must match parse_structure() when supplied. Model ID must be specified when
the structure has more than one model, and unresolved alternate locations
are rejected.

The output schema vacuum-evaluation/1 records source and parameter hashes,
kJ/mol energies, kJ/(mol nm) force vectors, and graph-ready positions in Å.
View in the **existing** DRAgoWing 3D renderer; no plotter is added to SSIS:

~~~python
from dragowing import graph_figure

view = evaluation["visualization"]
figure = graph_figure(view["nodes"], view["edges"], view["values"],
                      dims=3, positions=view["positions"],
                      title="Vacuum coordinates (angstrom)")
~~~

## Optimization-facing prepared problem (stdlib-only)

`seqlib.vacuum_problem.prepare_vacuum()` validates and snapshots the selected
model and explicit force-field parameters, then exposes conversions between
Angstrom display coordinates and flat nanometer optimization coordinates.
Aoi no longer needs to own these chemical units or the sign conversion from
forces to energy gradients:

~~~python
from seqlib.vacuum_problem import prepare_vacuum

problem = prepare_vacuum(structure, parameters, model="1")
initial_energy = problem.initial_report["energy_kj_mol"]["total"]
x0_nm = problem.initial_coordinates_nm
energy, gradient = problem.objective(x0_nm)
report = problem.evaluate_at(x0_nm)
positions_angstrom = problem.positions_angstrom(x0_nm)
~~~

The objective is a callable `(flat coordinates nm) -> (energy kJ/mol,
flat gradient kJ/(mol nm))` suitable for PythDRagoras
`minimize_gradient()`. It does **not** perform optimization itself.
Snapshots isolate a run from later caller mutations; invalid coordinate
counts, booleans, NaN, infinity and overlapping atoms are rejected.
`vacuum_evaluate()` remains the canonical chemical calculation and the
existing `vacuum-evaluation/1` result contract remains unchanged.

Repeated evaluation now compiles validated atom sites, bond topology,
nonbonded exclusions and explicit pair scaling **once per prepared problem**.
Both `vacuum_evaluate()` and the compiled path call the same energy/force
kernel. `objective()` avoids constructing a visualization/JSON-ready report
during optimizer iterations; `evaluate_at()` provides that report when needed.
No second physical solver, minimizer or new dependency was introduced.

The `scripts/benchmark_vacuum_compiled.py` microbenchmark compares the
canonical single-point route, prepared full reports and prepared gradients
on fixed synthetic inputs, verifies identical results, and emits
`prepare_ms` plus median times. Run:
`python -S scripts/benchmark_vacuum_compiled.py --atoms 32 --iterations 40`.
Run on the same interpreter and runner to evaluate actual speed; there is
no asserted timing threshold or inferred speedup from passing tests.
Angle/torsion forces and force-field quality validation remain future work.

## Scope and precision

Nonperiodic vacuum, relative permittivity 1, fixed-point-charge Coulomb
(no cutoff) plus Lorentz-Berthelot 12-6 Lennard-Jones and harmonic bond
length energies. Nonbonded 1-2/1-3 pairs are excluded, other pairs use
explicit scales or 1.0 by default. At most 256 atoms, O(N²).
No periodic boundary, solvation, polarization, angle/torsion/improper terms,
integrator, minimizer, or quantum treatment. This is a **single-point**
approximation, not a validated folding/MD/ab-initio workflow.

Next: chemically valid angle/torsion and 1-4 parameters; Aoi for numerical
optimization and convergence checking; OnTautoLogy for the parameter
provenance, assumptions and evidence relations; DRAgoWing for 3D rendering.
The maths/visualization engines should not be duplicated inside SSIS.
