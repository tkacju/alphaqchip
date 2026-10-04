"""Objectives: which evaluation outputs are optimised, in which direction and scale.

Objective values are mapped to a common *minimisation space*: maximised
objectives are negated, ``log10`` objectives are log-transformed (dominance is
invariant under monotone transforms, crowding distances and surrogates are
not). Missing or non-finite values map to +inf (worst).
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, field_validator

from alphaqchip.core.enums import ObjectiveDirection
from alphaqchip.core.estimate import Statistic
from alphaqchip.core.units import validate_unit
from alphaqchip.evaluation.interfaces import CandidateEvaluation

FloatArray = npt.NDArray[np.float64]


class Objective(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    quantity: str
    direction: ObjectiveDirection = ObjectiveDirection.MINIMIZE
    unit: str = ""
    scale: Literal["linear", "log10"] = "linear"
    statistic: Statistic = "median"
    role: Literal["primary", "intermediate"] = "primary"
    description: str = ""

    @field_validator("unit")
    @classmethod
    def _unit(cls, unit: str) -> str:
        return validate_unit(unit)

    def transform(self, values: FloatArray | float) -> FloatArray:
        """Map raw values (in ``unit``) to minimisation space."""
        v = np.asarray(values, dtype=float)
        if self.scale == "log10":
            with np.errstate(divide="ignore", invalid="ignore"):
                # zero maps to the smallest representable decade; negatives are invalid
                v = np.where(v >= 0, np.log10(np.maximum(v, 1e-300)), np.nan)
        if self.direction is ObjectiveDirection.MAXIMIZE:
            v = -v
        return np.where(np.isfinite(v), v, np.inf)

    def value(self, evaluation: CandidateEvaluation) -> float:
        est = evaluation.outputs.get(self.quantity)
        return float("nan") if est is None else est.statistic(self.statistic, self.unit or None)


def primary(objectives: Sequence[Objective]) -> list[Objective]:
    return [o for o in objectives if o.role == "primary"]


def objective_matrix(
    evaluations: Sequence[CandidateEvaluation], objectives: Sequence[Objective]
) -> FloatArray:
    """(n_candidates, n_objectives) matrix in minimisation space."""
    if not evaluations:
        return np.zeros((0, len(objectives)))
    cols = [o.transform(np.array([o.value(e) for e in evaluations])) for o in objectives]
    return np.column_stack(cols)


def objective_samples(
    evaluations: Sequence[CandidateEvaluation], objectives: Sequence[Objective]
) -> FloatArray | None:
    """(n_candidates, n_samples, n_objectives) Monte Carlo samples in minimisation space.

    Requires evaluations produced with ``keep_samples=True``; returns None otherwise.
    """
    if not evaluations:
        return None
    blocks = []
    for ev in evaluations:
        samples = ev.objective_samples
        if not all(o.quantity in samples for o in objectives):
            return None
        cols = []
        for o in objectives:
            raw = samples[o.quantity]
            unit_from = ev.outputs[o.quantity].unit
            if o.unit and unit_from != o.unit:
                from alphaqchip.core.units import convert

                raw = np.asarray(convert(raw, unit_from, o.unit), dtype=float)
            cols.append(o.transform(raw))
        blocks.append(np.column_stack(cols))
    n = min(b.shape[0] for b in blocks)
    return np.stack([b[:n] for b in blocks])
