"""Cooling classes, thermodynamic cooling power and per-logical-qubit cost roll-up.

The Carnot relation is exact: removing heat Q at T_cold and rejecting it at
T_hot needs at least W = Q (T_hot - T_cold) / T_cold. Real cryocoolers reach a
small fraction of Carnot efficiency; that fraction is an input (``carnot_fraction``).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.estimate import CostEstimate, PowerEstimate

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


class CoolingClass(BaseModel):
    """A cooling technology applicable when the coldest stage is >= ``min_stage_temperature_K``."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    min_stage_temperature_K: float = Field(ge=0)
    fixed_cost: CostEstimate
    fixed_power: PowerEstimate
    carnot_fraction: float = Field(gt=0, le=1)


def select_cooling_class(classes: Sequence[CoolingClass], coldest_stage_K: float) -> CoolingClass:
    """Warmest qualifying class: highest threshold not above the coldest stage temperature."""
    eligible = [c for c in classes if c.min_stage_temperature_K <= coldest_stage_K]
    if not eligible:
        raise ValueError(f"no cooling class covers a stage at {coldest_stage_K} K")
    return max(eligible, key=lambda c: c.min_stage_temperature_K)


def carnot_input_power(
    heat_load_W: ArrayLike, T_cold_K: ArrayLike, T_hot_K: float = 300.0
) -> FloatArray:
    """Minimum work rate to pump ``heat_load_W`` from T_cold to T_hot (0 if T_cold >= T_hot)."""
    tc = np.asarray(T_cold_K, dtype=float)
    factor = np.clip((T_hot_K - tc) / tc, 0.0, None)
    return np.asarray(heat_load_W, dtype=float) * factor
