"""Circuit-level noise model of the abstract QEC qubit (one quantum cell = one qubit).

Two consumers:

* the Stim adapter, which needs per-location error probabilities;
* the TOY analytic estimator, which collapses them into one effective rate
  ``p_eff`` with configurable weights (:class:`ToyNoiseWeights`). The default
  weights sum to 1, so uniform noise p maps to p_eff = p. This collapse is a
  placeholder; calibrate it against Stim + PyMatching (Phase 5).
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator

from alphaqchip.control.gates import depolarizing_parameter
from alphaqchip.core.provenance import Provenance

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


class CircuitNoiseModel(BaseModel):
    """Per-round error budget of a syndrome-extraction cycle."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    p_1q: float = Field(ge=0, le=1, description="average infidelity, single-qubit Clifford")
    p_2q: float = Field(ge=0, le=1, description="average infidelity, entangling gate")
    p_meas: float = Field(ge=0, le=1, description="assignment error")
    p_reset: float = Field(ge=0, le=1, description="preparation error")
    p_idle: float = Field(ge=0, le=1, description="Pauli error probability per round on data")
    p_leak: float = Field(default=0.0, ge=0, le=1)
    erasure_fraction_2q: float = Field(default=0.0, ge=0, le=1)
    t_round_s: float = Field(gt=0)
    idle_pauli: tuple[float, float, float] | None = Field(
        default=None,
        description="fractions (x, y, z) of p_idle; None: depolarising (1/3 each). Dephasing-"
        "dominated idling is mostly Z, which an X-basis memory feels in full",
    )
    provenance: Provenance | None = None
    notes: str | None = None

    def stim_parameters(self) -> dict[str, float]:
        """Parameters for ``stim.Circuit.generated('surface_code:...')``.

        Limitations (documented, not hidden): Stim's generator applies one
        ``after_clifford_depolarization`` to single- and two-qubit Cliffords, so
        the two-qubit value is used for both (conservative); leakage is folded
        into depolarising noise; erasures are treated as Pauli errors.
        """
        p2 = float(depolarizing_parameter(min(1.0, self.p_2q + self.p_leak), 2))
        return {
            "after_clifford_depolarization": min(p2, 15.0 / 16.0),
            "before_round_data_depolarization": min(self.p_idle, 0.75),
            "before_measure_flip_probability": min(self.p_meas, 0.5),
            "after_reset_flip_probability": min(self.p_reset, 0.5),
        }

    def stim_channels(self) -> dict[str, float]:
        """Channel parameters for a circuit with separate gate noise (``build_memory_circuit``).

        Average gate infidelities r become depolarising parameters (1q: 3r/2, 2q: 5r/4);
        leakage is folded into the two-qubit channel, erasures count as Pauli errors.
        """
        p1 = float(depolarizing_parameter(min(1.0, self.p_1q), 1))
        p2 = float(depolarizing_parameter(min(1.0, self.p_2q + self.p_leak), 2))
        return {
            "depolarize1": min(p1, 0.75),
            "depolarize2": min(p2, 15.0 / 16.0),
            "idle": min(self.p_idle, 0.75),
            "measure": min(self.p_meas, 0.5),
            "reset": min(self.p_reset, 0.5),
        }

    def scaled(self, factor: float) -> CircuitNoiseModel:
        """Every error probability multiplied by ``factor`` (capped at 1): the same noise
        mix at another overall strength."""
        update = {
            name: min(1.0, getattr(self, name) * factor)
            for name in ("p_1q", "p_2q", "p_meas", "p_reset", "p_idle", "p_leak")
        }
        return self.model_copy(update=update)


class ToyNoiseWeights(BaseModel):
    """TOY weights for collapsing a circuit noise model into one effective error rate."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    w_1q: float = 0.1
    w_2q: float = 0.5
    w_meas: float = 0.15
    w_reset: float = 0.1
    w_idle: float = 0.15
    w_leak: float = 1.0
    w_correlated: float = 1.0
    erasure_weight: float = Field(
        default=0.25,
        ge=0.0,
        le=1.0,
        description="relative cost of a heralded erasure vs a Pauli error",
    )

    @model_validator(mode="after")
    def _check(self) -> ToyNoiseWeights:
        core = self.w_1q + self.w_2q + self.w_meas + self.w_reset + self.w_idle
        if abs(core - 1.0) > 1e-6:
            raise ValueError(f"core weights (1q, 2q, meas, reset, idle) must sum to 1, got {core}")
        return self


def effective_error_rate(
    *,
    p_1q: ArrayLike,
    p_2q: ArrayLike,
    p_meas: ArrayLike,
    p_reset: ArrayLike,
    p_idle: ArrayLike,
    p_leak: ArrayLike = 0.0,
    p_correlated: ArrayLike = 0.0,
    erasure_fraction_2q: ArrayLike = 0.0,
    weights: ToyNoiseWeights,
) -> FloatArray:
    """TOY effective physical error rate (vectorised)."""
    e = np.asarray(erasure_fraction_2q, dtype=float)
    p2_eff = np.asarray(p_2q, dtype=float) * ((1.0 - e) + weights.erasure_weight * e)
    return (
        weights.w_1q * np.asarray(p_1q, dtype=float)
        + weights.w_2q * p2_eff
        + weights.w_meas * np.asarray(p_meas, dtype=float)
        + weights.w_reset * np.asarray(p_reset, dtype=float)
        + weights.w_idle * np.asarray(p_idle, dtype=float)
        + weights.w_leak * np.asarray(p_leak, dtype=float)
        + weights.w_correlated * np.asarray(p_correlated, dtype=float)
    )
