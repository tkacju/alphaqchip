"""Optimal-control interfaces (GRAPE / Krotov / CRAB) - not implemented yet.

A control optimiser receives a drift Hamiltonian, control Hamiltonians and a
target operation, and returns pulses plus a predicted fidelity. Plugging one in
replaces the closed-form gate-time and error relations of the toy pipeline for
selected operations (fidelity level F5 when run against an open-system model).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import FidelityLevel

ComplexArray = npt.NDArray[np.complex128]


@dataclass(frozen=True)
class ControlProblem:
    drift_hz: ComplexArray
    controls_hz: tuple[ComplexArray, ...]
    target_unitary: ComplexArray
    duration_s: float
    n_slices: int = 100
    max_amplitude_hz: float | None = None
    subspace: tuple[int, ...] | None = None  # Hilbert-space indices of the qubit subspace


@dataclass(frozen=True)
class ControlSolution:
    amplitudes_hz: npt.NDArray[np.float64]  # (n_controls, n_slices)
    fidelity: float
    converged: bool
    diagnostics: dict[str, float] = field(default_factory=dict)


@runtime_checkable
class ControlOptimizer(Protocol):
    name: str
    fidelity_level: FidelityLevel

    def optimize(self, problem: ControlProblem) -> ControlSolution: ...


class GrapeOptimizer:
    """Placeholder. Planned: GRAPE on top of :mod:`alphaqchip.spin.hamiltonian` (or qutip-qtrl)."""

    name = "grape"
    fidelity_level = FidelityLevel.F5_OPEN_SYSTEM

    def optimize(self, problem: ControlProblem) -> ControlSolution:
        raise NotImplementedError(
            "GRAPE is not implemented yet; see docs/roadmap.md (Control). The toy pipeline uses "
            "closed-form pulse durations and coherence-limited errors instead."
        )


def unitary_fidelity(u: ComplexArray, target: ComplexArray) -> float:
    """Phase-insensitive gate fidelity |Tr(U^dag V)|^2 / d^2."""
    d = target.shape[0]
    return float(np.abs(np.trace(target.conj().T @ u)) ** 2 / d**2)
