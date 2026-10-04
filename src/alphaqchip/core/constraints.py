"""Constraints on evaluation outputs.

A constraint compares one statistic of an output estimate (e.g. the median of
``thermal.coldest_stage_temperature``) against a threshold. Hard constraints
decide feasibility; soft constraints are reported only.

Violations are normalised so that different constraints can be summed for
constrained domination (Deb's rules): linear constraints use the relative
excess, log-scale constraints the excess in decades. A missing quantity counts
as a violation of :data:`MISSING_VIOLATION` (the evaluation could not show
the constraint is met).
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from alphaqchip.core.enums import ConstraintSeverity
from alphaqchip.core.estimate import Estimate, Statistic
from alphaqchip.core.units import validate_unit

MISSING_VIOLATION = 1.0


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
