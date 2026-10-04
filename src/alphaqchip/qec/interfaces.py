"""Logical-error estimator interface and shared result type."""

from __future__ import annotations

import math
from typing import Protocol, runtime_checkable

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import FidelityLevel, QECCodeFamily
from alphaqchip.core.provenance import Provenance
from alphaqchip.qec.noise_model import CircuitNoiseModel


class LogicalErrorEstimate(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    code: QECCodeFamily = QECCodeFamily.ROTATED_SURFACE
    distance: int
    rounds: int
    logical_error_per_shot: float
    logical_error_per_round: float
    ci_low_per_round: float | None = None
    ci_high_per_round: float | None = None
    shots: int | None = None
    method: str
    provenance: Provenance
    notes: str | None = Field(default=None)


@runtime_checkable
class LogicalErrorEstimator(Protocol):
    name: str
    fidelity: FidelityLevel
    is_toy: bool

    def estimate(
        self, noise: CircuitNoiseModel, distance: int, rounds: int | None = None
    ) -> LogicalErrorEstimate: ...


def per_round_from_per_shot(p_shot: float, rounds: int) -> float:
    """Invert P(odd number of flips in r rounds) = (1 - (1 - 2 eps)^r) / 2."""
    if rounds < 1:
        raise ValueError("rounds must be >= 1")
    p_shot = min(max(p_shot, 0.0), 0.5)
    return 0.5 * (1.0 - (1.0 - 2.0 * p_shot) ** (1.0 / rounds))


def wilson_interval(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    denom = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return max(0.0, centre - half), min(1.0, centre + half)
