"""Optimization-ready SSIS vacuum problem; numerical minimization stays external.

The initial evaluator and repeated trial evaluations use the same canonical
vacuum_model force kernel. The compiled topology avoids repeated force-field
validation without introducing a second solver or optimizer.
"""
from copy import deepcopy
import math

from .vacuum_model import _evaluate_interactions, _prepare_model, vacuum_evaluate


class VacuumProblem:
    """Snapshot one validated model for repeated energy/gradient evaluations.

    Coordinates accepted by objective/evaluate_at are flat nm values;
    atom coordinates in structure records and visualization remain Angstrom.
    Forces are kJ/(mol nm), gradients are their negatives. The constructor
    takes a private snapshot so later mutations to inputs cannot change a run.
    """

    def __init__(self, structure, parameters, *, model=None):
        self._structure = deepcopy(structure)
        self._parameters = deepcopy(parameters)
        initial = vacuum_evaluate(self._structure, self._parameters, model=model)
        self._initial = initial
        self.model = initial["model"]
        # Parse and validate topology once per prepared problem, never per step.
        # Both routes share vacuum_model's canonical validation and math kernel.
        (_model, _atoms, _xyz, charges, sigmas, epsilons,
         bonds, exclusions, scales, angular) = _prepare_model(
            self._structure, self._parameters, model=self.model
        )
        self._terms = (tuple(charges), tuple(sigmas), tuple(epsilons),
                       bonds, frozenset(exclusions), scales, angular)
        self._indices = tuple(i for i, atom in enumerate(self._structure["atoms"])
                              if atom.model == self.model)
        self.initial_coordinates_nm = tuple(
            component / 10.0 for i in self._indices
            for component in (self._structure["atoms"][i].x,
                              self._structure["atoms"][i].y,
                              self._structure["atoms"][i].z)
        )

    @property
    def initial_report(self):
        """Defensive copy of the run's original single-point report."""
        return deepcopy(self._initial)

    def _coordinates(self, coordinates_nm):
        if not isinstance(coordinates_nm, (tuple, list)):
            raise ValueError("coordinates_nm must be a flat sequence")
        if len(coordinates_nm) != 3 * len(self._indices):
            raise ValueError("coordinate count must match selected model")
        if any(type(v) not in (float, int) or not math.isfinite(v)
               for v in coordinates_nm):
            raise ValueError("coordinates_nm must contain finite numbers")
        return tuple(float(v) for v in coordinates_nm)

    def positions_angstrom(self, coordinates_nm):
        """DRAgoWing-compatible selected-model coordinates (Angstrom)."""
        coords = self._coordinates(coordinates_nm)
        return {f"a{k}": [10 * v for v in coords[3*k:3*k+3]]
                for k in range(len(self._indices))}

    def evaluate_at(self, coordinates_nm):
        """Evaluate prevalidated interactions without reparsing the forcefield.

        Round-trip coordinates through Angstrom exactly as the original
        structure_at() -> vacuum_evaluate() path did, to preserve floating
        point evaluation order and byte-for-byte report equivalence.
        """
        coords = self._coordinates(coordinates_nm)
        if coords == self.initial_coordinates_nm:
            return deepcopy(self._initial)
        xyz = tuple(tuple((v * 10) / 10 for v in coords[k:k+3])
                    for k in range(0, len(coords), 3))
        charges, sigmas, epsilons, bonds, exclusions, scales, angular = self._terms
        energies, forces, pair_count = _evaluate_interactions(
            xyz, charges, sigmas, epsilons, bonds, exclusions, scales, angular
        )
        report = deepcopy(self._initial)
        report["energy_kj_mol"] = {**energies, "total": math.fsum(energies.values())}
        report["forces_kj_mol_nm"] = forces
        report["nonbonded_pair_count"] = pair_count
        report["visualization"]["positions"] = self.positions_angstrom(coords)
        return report

    def objective(self, coordinates_nm):
        """PythDRagoras energy/gradient without full report/plot data allocation."""
        coords = self._coordinates(coordinates_nm)
        if coords == self.initial_coordinates_nm:
            report = self._initial
            energy = report["energy_kj_mol"]["total"]
            forces = report["forces_kj_mol_nm"]
        else:
            xyz = tuple(tuple((v * 10) / 10 for v in coords[k:k+3])
                    for k in range(0, len(coords), 3))
            charges, sigmas, epsilons, bonds, exclusions, scales, angular = self._terms
            terms, forces, _pair_count = _evaluate_interactions(
                xyz, charges, sigmas, epsilons, bonds, exclusions, scales, angular
            )
            energy = math.fsum(terms.values())
        if len(forces) != len(self._indices) or any(len(row) != 3 for row in forces):
            raise ValueError("SSIS force vectors do not match coordinates")
        gradient = [-v for row in forces for v in row]
        if any(type(v) not in (float, int) or not math.isfinite(v) for v in gradient):
            raise ValueError("SSIS produced a nonfinite gradient")
        return energy, gradient


def prepare_vacuum(structure, parameters, *, model=None):
    """Validate a vacuum problem once; return an optimizer-independent adapter."""
    return VacuumProblem(structure, parameters, model=model)
