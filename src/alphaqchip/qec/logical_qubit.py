"""TOY analytic surface-code model and logical-qubit resource bookkeeping.

Heuristic per-round logical error of a distance-d rotated surface code::

    p_L(d) = A * (p_eff / p_th) ** ((d + 1) / 2),  capped at ``max_logical_error``

Defaults A = 0.1, p_th = 0.01 follow the commonly used circuit-level fit
``p_L = 0.1 (100 p)^((d+1)/2)`` (used in this project's learnings of
2026-09-13). It is a heuristic for uniform depolarising circuit noise, NOT a
property of any device. Replace with :func:`calibrate_toy_model` on Stim +
PyMatching data, or with a code-specific estimator.

Resource count of the rotated surface code: d^2 data + (d^2 - 1) measure
qubits = 2 d^2 - 1 cells per logical qubit (memory only; no magic-state
factories or routing).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import FidelityLevel, QECCodeFamily, SourceType
from alphaqchip.core.provenance import Provenance
from alphaqchip.qec.interfaces import LogicalErrorEstimate
from alphaqchip.qec.noise_model import CircuitNoiseModel, ToyNoiseWeights, effective_error_rate

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


def rotated_surface_code_cells(distance: int) -> int:
    if distance < 3 or distance % 2 == 0:
        raise ValueError("distance must be odd and >= 3")
    return 2 * distance * distance - 1


class ToySurfaceCodeModel(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    threshold: float = Field(default=0.01, gt=0, lt=1)
    prefactor: float = Field(default=0.1, gt=0)
    max_logical_error: float = Field(default=0.5, gt=0, le=0.5)

    def logical_error_per_round(self, p_eff: ArrayLike, distance: int) -> FloatArray:
        p = np.asarray(p_eff, dtype=float)
        exponent = (distance + 1) / 2.0
        with np.errstate(over="ignore", invalid="ignore"):
            raw = self.prefactor * (p / self.threshold) ** exponent
        return np.minimum(raw, self.max_logical_error)

    def required_distance(self, p_eff: float, target: float, d_max: int) -> int | None:
        """Smallest odd d >= 3 meeting ``target`` per round, or None if unreachable."""
        if not np.isfinite(p_eff) or p_eff >= self.threshold:
            return None
        for d in range(3, d_max + 1, 2):
            if float(self.logical_error_per_round(p_eff, d)) <= target:
                return d
        return None

    @property
    def provenance(self) -> Provenance:
        return Provenance(
            source_type=SourceType.HEURISTIC,
            fidelity=FidelityLevel.F0_EMPIRICAL,
            notes=(
                f"heuristic p_L = {self.prefactor} (p/{self.threshold})^((d+1)/2); "
                "uniform circuit-noise surface-code fit, not device-specific"
            ),
        )


class AnalyticSurfaceCodeEstimator:
    """:class:`~alphaqchip.qec.interfaces.LogicalErrorEstimator` backed by the toy model."""

    name = "toy.analytic_surface_code"
    fidelity = FidelityLevel.F0_EMPIRICAL
    is_toy = True

    def __init__(self, model: ToySurfaceCodeModel, weights: ToyNoiseWeights) -> None:
        self.model = model
        self.weights = weights

    def estimate(
        self, noise: CircuitNoiseModel, distance: int, rounds: int | None = None
    ) -> LogicalErrorEstimate:
        rounds = rounds or distance
        p_eff = float(
            effective_error_rate(
                p_1q=noise.p_1q,
                p_2q=noise.p_2q,
                p_meas=noise.p_meas,
                p_reset=noise.p_reset,
                p_idle=noise.p_idle,
                p_leak=noise.p_leak,
                erasure_fraction_2q=noise.erasure_fraction_2q,
                weights=self.weights,
            )
        )
        per_round = float(self.model.logical_error_per_round(p_eff, distance))
        per_shot = 0.5 * (1.0 - (1.0 - 2.0 * per_round) ** rounds)
        return LogicalErrorEstimate(
            code=QECCodeFamily.ROTATED_SURFACE,
            distance=distance,
            rounds=rounds,
            logical_error_per_shot=per_shot,
            logical_error_per_round=per_round,
            method=self.name,
            provenance=Provenance.toy("toy analytic surface-code heuristic"),
        )


def calibrate_toy_model(
    points: Sequence[tuple[float, int, float]], max_logical_error: float = 0.5
) -> ToySurfaceCodeModel:
    """Fit (A, p_th) to ``(p_eff, d, p_L per round)`` data, e.g. from Stim + PyMatching.

    log p_L = log A + k log p - k log p_th with k = (d+1)/2 is linear in
    (log A, log p_th). Points with p_L <= 0 are ignored.
    """
    rows, rhs = [], []
    for p, d, p_l in points:
        if p_l <= 0 or p <= 0:
            continue
        k = (d + 1) / 2.0
        rows.append([1.0, -k])
        rhs.append(np.log(p_l) - k * np.log(p))
    if len(rows) < 2:
        raise ValueError("need at least two points with positive logical error rates")
    (log_a, log_pth), *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
    return ToySurfaceCodeModel(
        threshold=float(np.exp(log_pth)),
        prefactor=float(np.exp(log_a)),
        max_logical_error=max_logical_error,
    )
