"""Optimization-ready SSIS vacuum problem; numerical minimization stays external.

The evaluator is always the canonical vacuum_model.vacuum_evaluate. This
adapter owns chemical units, structure reconstruction and force signs, not an
optimizer or a second force-field implementation.
"""
from copy import deepcopy
from dataclasses import replace
import math

from .vacuum_model import vacuum_evaluate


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
        """Evaluate the canonical SSIS model without mutating source inputs."""
        coords = self._coordinates(coordinates_nm)
        atoms = list(self._structure["atoms"])
        for k, index in enumerate(self._indices):
            x, y, z = (10 * v for v in coords[3*k:3*k+3])
            atoms[index] = replace(atoms[index], x=x, y=y, z=z)
        return vacuum_evaluate({**self._structure, "atoms": atoms},
                               self._parameters, model=self.model)

    def objective(self, coordinates_nm):
        """PythDRagoras contract: (energy kJ/mol, flat dE/dx in kJ/mol/nm)."""
        report = self.evaluate_at(coordinates_nm)
        force = report["forces_kj_mol_nm"]
        if len(force) != len(self._indices) or any(len(row) != 3 for row in force):
            raise ValueError("SSIS force vectors do not match coordinates")
        gradient = [-v for row in force for v in row]
        if any(type(v) not in (float, int) or not math.isfinite(v) for v in gradient):
            raise ValueError("SSIS produced a nonfinite gradient")
        return report["energy_kj_mol"]["total"], gradient


def prepare_vacuum(structure, parameters, *, model=None):
    """Validate a vacuum problem once; return an optimizer-independent adapter."""
    return VacuumProblem(structure, parameters, model=model)
