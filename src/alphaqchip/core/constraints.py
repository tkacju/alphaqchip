"""Constraints on evaluation outputs.

A constraint compares one statistic of an output estimate (e.g. the median of
``thermal.coldest_stage_temperature``) against a threshold. Hard constraints
decide feasibility; soft constraints are reported only.

Violations are normalised so that different constraints can be summed for
constrained domination (Deb's rules): linear constraints use the relative
excess, log-scale constraints the excess in decades. A missing quantity counts
as a violation of :data:`MISSING_VIOLATION` (the evaluation could not show
the constraint is met).

Joint chance constraint
-----------------------
Statistics of single outputs ignore correlations between constraints and say
nothing about confidence. :func:`joint_satisfaction` evaluates every hard
constraint on every Monte Carlo sample; the fraction of samples in which *all*
hold is P(feasible). With a ``feasibility_probability`` policy (default 0.84 in
the shipped searches) a candidate is feasible only if P(feasible) reaches it,
and the shortfall is added to the violation (a gradient for constrained search).
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, field_validator

from alphaqchip.core.enums import ConstraintSeverity
from alphaqchip.core.estimate import Estimate, Statistic
from alphaqchip.core.units import validate_unit

MISSING_VIOLATION = 1.0
CHANCE_CONSTRAINT_NAME = "joint_chance_constraint"
FEASIBILITY_PROBABILITY_KEY = "feasibility.probability"


class Constraint(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str
    quantity: str = Field(description="Evaluation output key, e.g. 'qec.logical_error_per_round'.")
    operator: Literal["<=", ">="]
    threshold: float
    unit: str = ""
    severity: ConstraintSeverity = ConstraintSeverity.HARD
    statistic: Statistic = "median"
    scale: Literal["linear", "log10"] = "linear"
    description: str = ""

    @field_validator("unit")
    @classmethod
    def _valid_unit(cls, unit: str) -> str:
        return validate_unit(unit)


class ConstraintOutcome(BaseModel):
    model_config = ConfigDict(frozen=True)

    name: str
    quantity: str
    severity: ConstraintSeverity
    satisfied: bool
    value: float | None
    threshold: float
    unit: str
    violation: float = Field(ge=0.0)
    message: str


def evaluate_constraint(
    constraint: Constraint, outputs: Mapping[str, Estimate]
) -> ConstraintOutcome:
    est = outputs.get(constraint.quantity)
    value = None if est is None else est.statistic(constraint.statistic, constraint.unit)
    if value is None or not math.isfinite(value):
        return ConstraintOutcome(
            name=constraint.name,
            quantity=constraint.quantity,
            severity=constraint.severity,
            satisfied=False,
            value=value,
            threshold=constraint.threshold,
            unit=constraint.unit,
            violation=MISSING_VIOLATION,
            message=f"{constraint.quantity} unavailable; cannot show constraint is met",
        )
    thr = constraint.threshold
    ok = value <= thr if constraint.operator == "<=" else value >= thr
    violation = 0.0 if ok else _violation(value, thr, constraint)
    unit = f" {constraint.unit}" if constraint.unit else ""
    message = (
        f"{constraint.statistic} {constraint.quantity} = {value:.4g}{unit} "
        f"{'satisfies' if ok else 'violates'} {constraint.operator} {thr:.4g}{unit}"
    )
    return ConstraintOutcome(
        name=constraint.name,
        quantity=constraint.quantity,
        severity=constraint.severity,
        satisfied=ok,
        value=value,
        threshold=thr,
        unit=constraint.unit,
        violation=violation,
        message=message,
    )


def _violation(value: float, threshold: float, constraint: Constraint) -> float:
    if constraint.scale == "log10":
        if value <= 0 or threshold <= 0:
            return MISSING_VIOLATION
        decades = math.log10(value / threshold)
        return abs(decades)
    denom = abs(threshold) if threshold != 0 else 1.0
    return abs(value - threshold) / denom


def evaluate_constraints(
    constraints: Sequence[Constraint], outputs: Mapping[str, Estimate]
) -> list[ConstraintOutcome]:
    return [evaluate_constraint(c, outputs) for c in constraints]


def total_violation(outcomes: Sequence[ConstraintOutcome]) -> float:
    """Sum of normalised violations of hard constraints (0 means feasible)."""
    return float(sum(o.violation for o in outcomes if o.severity is ConstraintSeverity.HARD))


def is_feasible(outcomes: Sequence[ConstraintOutcome]) -> bool:
    return all(o.satisfied for o in outcomes if o.severity is ConstraintSeverity.HARD)


def satisfied_mask(
    constraint: Constraint, samples: npt.NDArray[np.float64]
) -> npt.NDArray[np.bool_]:
    """Per-sample satisfaction of one constraint (non-finite samples count as violations)."""
    values = np.asarray(samples, dtype=float)
    with np.errstate(invalid="ignore"):
        ok = (
            values <= constraint.threshold
            if constraint.operator == "<="
            else values >= constraint.threshold
        )
    return np.asarray(ok & np.isfinite(values), dtype=bool)


def joint_satisfaction(
    constraints: Sequence[Constraint],
    samples: Mapping[str, npt.NDArray[np.float64]],
    n_samples: int,
) -> npt.NDArray[np.bool_]:
    """Samples in which every *hard* constraint holds. ``samples`` maps a constraint
    quantity to its draws in the constraint's unit; a missing quantity fails all draws."""
    joint = np.ones(n_samples, dtype=bool)
    for constraint in constraints:
        if constraint.severity is not ConstraintSeverity.HARD:
            continue
        draws = samples.get(constraint.quantity)
        if draws is None:
            return np.zeros(n_samples, dtype=bool)
        joint &= satisfied_mask(constraint, draws)
    return joint


def chance_outcome(probability: float, min_probability: float) -> ConstraintOutcome:
    """Hard outcome of the joint chance constraint P(all hard constraints) >= min_probability."""
    ok = probability >= min_probability
    return ConstraintOutcome(
        name=CHANCE_CONSTRAINT_NAME,
        quantity=FEASIBILITY_PROBABILITY_KEY,
        severity=ConstraintSeverity.HARD,
        satisfied=ok,
        value=probability,
        threshold=min_probability,
        unit="",
        violation=0.0 if ok else min_probability - probability,
        message=(
            f"P(all hard constraints hold jointly) = {probability:.3f} "
            f"{'satisfies' if ok else 'violates'} >= {min_probability:g}"
        ),
    )
