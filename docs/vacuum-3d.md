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
seqlib/protein/features.py and seqlib/protein_ionization.py must not be silently
substituted for atom-level force-field charges.

Bond entries have fields:
~~~json
{"atoms": [0, 1], "r0_nm": 0.15, "k_kj_mol_nm2": 1000}
~~~
Explicit harmonic angles, periodic proper torsions and harmonic impropers
are also supported in the same forcefield. Indices are zero-based, order
matters for the oriented dihedral phase and force; stiffnesses are nonnegative:

~~~json
{
  "angles": [
    {"atoms": [0, 1, 2], "theta0_deg": 110.0, "k_kj_mol_rad2": 280.0}
  ],
  "torsions": [
    {"atoms": [0, 1, 2, 3], "periodicity": 3, "phase_deg": 25.0,
     "k_kj_mol": 4.0}
  ],
  "impropers": [
    {"atoms": [0, 1, 2, 3], "phi0_deg": 0.0, "k_kj_mol_rad2": 15.0}
  ]
}
~~~

- Angle: `E = k*(theta - theta0)^2/2`, angles in radians for calculation;
  its two bonds `0-1` and `1-2` must be listed explicitly.
- Proper torsion: `E = k*(1 + cos(n*phi - phase))`; consecutive
  bonds `0-1`, `1-2`, `2-3` must be listed explicitly. Multiple Fourier
  terms on one quartet are allowed with distinct periodicity or phase.
- Improper: `E = k*wrap(phi - phi0)^2/2` with `wrap` in
  `(-pi, pi]`. Atom at **index position 1** is central and must be
  bonded to the other three specified sites. Improper phase depends on
  the **given atom order**, not merely their set.
- For torsions, the oriented angle is computed using
  `a = r0-r1, b = r2-r1, c = r2-r3`,
  `n1 = a × b, n2 = b × c`, and
  `phi = atan2((n1 × n2) · b / |b|, n1 · n2)`.
  This sign convention must be respected when importing force-field phases.
- Overlapping, collinear angle/torsion planes, duplicated terms, invalid
  connectivity or parameters, and improper cusp angles are rejected.
  Inputs must carry **explicit** chemically justified parameters; this
  implementation does not infer atom types or parameters from the sequence.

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

## Reusable isolated two-site analytic reference

Use `seqlib.vacuum_reference.isolated_pair_reference()` as an **independent
closed-form oracle** for an unbonded pair. The oracle accepts exactly two
site records with `charge_e`, `sigma_nm`, and `epsilon_kj_mol`; it does not
parse a PDB, invoke the production force kernel, or infer molecular topology.

~~~python
from seqlib.vacuum_reference import (
    isolated_pair_reference, bracketed_pair_minimum,
)

two_sites = [
    {"charge_e": 0.05, "sigma_nm": 0.3, "epsilon_kj_mol": 0.2},
    {"charge_e": -0.05, "sigma_nm": 0.3, "epsilon_kj_mol": 0.2},
]
reference = isolated_pair_reference(1.0, two_sites)
# reference["energy_kj_mol"] -> coulomb, lennard_jones, total
# reference["denergy_dr_kj_mol_nm"] -> independent analytic dE/dr
minimum_nm = bracketed_pair_minimum(two_sites, 0.30, 0.40)
~~~

The radial derivative is that of
`E(r) = C*q0*q1/r + 4*epsilon*((sigma/r)^12 - (sigma/r)^6)`,
with the optional `coulomb_scale` and `lj_scale` each in [0,1].
`C=138.935458` is the common physical Coulomb constant, while the oracle
uses a **separate scalar derivation**, not the Cartesian SSIS evaluator.
For sites on the x-axis at `x0 < x1`, the first atom's x-force equals
`dE/dr`, the second's is its negative. Distances are nm; energies are
kJ/mol, and derivatives are kJ/(mol nm).

The bounded bracket helper bisects the independent analytic derivative;
it **requires** the user-provided lower derivative to be negative and the
upper derivative positive. It does not discover minima, replace
PythDRagoras, or validate the forcefield chemically.

From a checkout, the CLI uses the same reference, without installing
third-party packages:

~~~sh
python -S ssis.py pair-reference --distance-nm 1.0 --parameters forcefield.json
python -S ssis.py pair-reference --distance-nm 1.0 --parameters forcefield.json --bracket-nm 0.3 0.4
~~~

The CLI accepts `vacuum-forcefield/1` JSON containing **exactly two sites
and no bonds/angles/torsions/impropers**. It honors at most one explicit
`pair_scales` entry for atom indices 0 and 1; an isolated pair is never
silently derived from a bonded or excluded model. Inputs are bounded,
NaN/Inf and invalid scales are rejected, and no evidence receipt is
fabricated.

This is now the canonical home of Aoi C004's former inline
`analytic_pair()` and `equilibrium_nm()` helpers. Aoi calls these
published functions for comparison but retains orchestration and
OnTautoLogy evidence checks.

## SSIS-owned general verification (2 atoms through multibody systems)

The scientific verification implementation lives in SSIS, **not Aoi**.
The same API checks two-atom Coulomb/LJ, multi-atom bonded and nonbonded
models, and angular/torsion/improper force fields. It is independent of
NagoyAction, DRAgoWing and OnTautoLogy.

~~~python
from seqlib.vacuum_validation import (
    verify_vacuum_structure,
    verify_vacuum_gradient,
    multibody_radial_reference,
)
from seqlib.vacuum_problem import prepare_vacuum

check = verify_vacuum_structure(structure, forcefield)
assert check["passed"], check
# Or, when many geometries share the same prepared forcefield:
problem = prepare_vacuum(structure, forcefield)
check = verify_vacuum_gradient(problem, indices=[0, 3, 7], step_nm=1e-6)
~~~

`verify_vacuum_structure()` uses **central finite differences** of the
full SSIS report energy to test the fast optimizer-facing analytical
gradients. It reports each selected coordinate's numerical/analytic slope,
absolute error, threshold and pass/fail, and checks all coordinates by
default (up to 768 components). The step and tolerances are explicit.
Invalid, duplicate or out-of-range coordinate indices, singular
perturbations and nonfinite results fail closed. A finite but incorrect
gradient returns `passed=false`; it is not silently accepted.

`multibody_radial_reference()` independently sums the scalar two-atom
Coulomb/LJ reference over all nonexcluded pairs, plus explicit harmonic
bonds. It handles multiple atom sites, 1-2/1-3 exclusions and pair scales;
it **rejects angular terms** rather than pretending the radial-only oracle
covers them. Use `verify_vacuum_structure()` for full angular force fields.
Neither function estimates molecular structures or does numerical
minimization.

The ordinary `vacuum` CLI offers an optional gradient check without a
separate test runner:

~~~sh
python -S ssis.py vacuum molecule.pdb --input-format pdb \
  --parameters forcefield.json --verify-gradient
~~~

This wraps `vacuum-evaluation/1` and the verification report in
`vacuum-validated-evaluation/1`. On a numerical mismatch the CLI returns
exit code 2. Without `--verify-gradient`, the normal evaluation output
remains unchanged.

Aoi only exercises complete experimental pipelines and verifies evidence
and rendered artifacts. It does not maintain its own two-atom/multi-atom
force oracle, finite-difference formula or scientific tolerances.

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
For explicit angular workloads, add `--angular` to the benchmark (at least
four atoms). It compiles angle, proper torsion and improper terms and checks
complete energy and gradient parity for every evaluated pose.
Run on the same interpreter and runner to evaluate actual speed; there is
no asserted timing threshold or inferred speedup from passing tests.
Angle/torsion/improper analytic forces are implemented; independent force-field\nquality validation and general parameterization remain future work.

## Scope and precision

Nonperiodic vacuum, relative permittivity 1, fixed-point-charge Coulomb
(no cutoff) plus Lorentz-Berthelot 12-6 Lennard-Jones and harmonic bond
length, angle, periodic proper torsion and harmonic improper energies.\nNonbonded 1-2/1-3 pairs are excluded, other pairs use
explicit scales or 1.0 by default. At most 256 atoms, O(N²).
No periodic boundary, solvation, polarization, automatic parameterization,
integrator, minimizer, or quantum treatment. This is a **single-point**
approximation, not a validated folding/MD/ab-initio workflow.

Next: independent chemical validation of angle/torsion and 1-4 parameters;
Aoi for numerical optimization and convergence checking; OnTautoLogy for the parameter
provenance, assumptions and evidence relations; DRAgoWing for 3D rendering.
The maths/visualization engines should not be duplicated inside SSIS.

## Explicit typed parameters for SSIS idealized protein models

The new `protein-forcefield` command compiles a deliberately limited,
versioned interchange format to the existing `vacuum-forcefield/1`.
It does not infer charges from element names, select histidine protonation
or terminal variants, fit parameters, import an arbitrary AMBER/CHARMM
library, or guarantee a physically complete protein.

Library schema `protein-forcefield-library/1` requires:

- `scope`: exact model schema (`ideal-protein-backbone/1` or
  `ideal-protein-heavy/1`), `source` and declared `source_sha256`.
- `atom_types`: mapping from type name to element, sigma_nm and epsilon_kj_mol.
- `variants`: mapping from an explicit variant name to residue (three-letter
  code) and atoms (mapping from atom name to type and charge_e).
  Atom inventory must match the modeled residue exactly.
- `bonds`: exact two-type rows with r0_nm and k_kj_mol_nm2.
- `angles`: exact three-type rows with theta0_deg and k_kj_mol_rad2.
- `torsions`: exact four-type rows with a list of terms (periodicity,
  phase_deg, k_kj_mol); empty list explicitly disables that proper path.
- `scale14`: explicit Coulomb and LJ scales in [0,1].
  These apply to unique shortest-distance-three pairs only.

Selection schema `protein-forcefield-selection/1` requires a mapping
`variants` from each chain:residue_id to a variant name and an explicit
`impropers` list (ordered atom_ids, phi0_deg, k_kj_mol_rad2; central
atom is the second). An empty list explicitly declares no improper
terms for the supplied model, not chemical evidence that none are needed.

```sh
python -S ssis.py protein-forcefield model.json --library library.json --selection selection.json
python -S ssis.py protein-forcefield model.json --library library.json --selection selection.json --evaluate
```

The first returns a coverage report (exit 2 if unresolved) and emits
parameters only when all required entries resolve. It binds the ordered
atom IDs, model, library and selection with SHA-256. Source provenance
in the supplied library is declared, not independently authenticated.
The second calls the unchanged vacuum energy/force kernel only for
complete assignments at or below its existing atom limit. Both retain
idealized status. The regression uses synthetic, deliberately nonphysical
parameters and an independent Coulomb calculation. No production force
field is bundled, and actual p53 parameterization/energy is unverified.
