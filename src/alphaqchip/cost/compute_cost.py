"""Cost of *computing* an evaluation (core-hours, GPU-hours).

Evaluators declare an estimated compute cost so that a multi-fidelity
scheduler can decide which candidates deserve an expensive evaluation
(cheap filters first, DFT / NequIP / open-system simulation only where the
expected information gain justifies it).
"""

from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field


class ComputeCost(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    cpu_core_hours: float = Field(default=0.0, ge=0)
    gpu_hours: float = Field(default=0.0, ge=0)
    peak_memory_gb: float = Field(default=0.0, ge=0)
    notes: str | None = None

    def __add__(self, other: ComputeCost) -> ComputeCost:
        return ComputeCost(
            cpu_core_hours=self.cpu_core_hours + other.cpu_core_hours,
            gpu_hours=self.gpu_hours + other.gpu_hours,
            peak_memory_gb=max(self.peak_memory_gb, other.peak_memory_gb),
        )


class ComputeRates(BaseModel):
    """Accounting rates (set per allocation; defaults are zero, not guesses)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    usd_per_cpu_core_hour: float = Field(default=0.0, ge=0)
    usd_per_gpu_hour: float = Field(default=0.0, ge=0)


def compute_cost_usd(cost: ComputeCost, rates: ComputeRates) -> float:
    return (
        cost.cpu_core_hours * rates.usd_per_cpu_core_hour + cost.gpu_hours * rates.usd_per_gpu_hour
    )


NEGLIGIBLE = ComputeCost(cpu_core_hours=1e-6, notes="closed-form toy evaluator")
