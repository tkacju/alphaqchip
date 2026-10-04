"""Interfaces for future device models (circuit QED readout, photonic loss budgets,
electrical spin-to-charge readout, ...).

Device models turn component and material properties into operation-level
properties (duration, error, leakage). The built-in toy pipeline uses the
closed-form functions in this package; higher-fidelity models implement
:class:`OperationModel` and are selected per operation mechanism.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.core.models import Candidate, Operation

FloatArray = npt.NDArray[np.float64]


@runtime_checkable
class OperationModel(Protocol):
    """Maps an operation to Monte Carlo samples of (duration s, average error)."""

    name: str
    fidelity: FidelityLevel
    is_toy: bool

    def supports(self, candidate: Candidate, operation: Operation) -> bool: ...

    def sample(
        self, candidate: Candidate, operation: Operation, n: int, rng: np.random.Generator
    ) -> tuple[FloatArray, FloatArray]: ...
