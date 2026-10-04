"""Typed settings of the built-in toy evaluators (loaded from configs/physics and configs/cost)."""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.cost.device_cost import CoolingClass
from alphaqchip.qec.noise_model import ToyNoiseWeights
from alphaqchip.spin.coherence import COHERENCE_METRICS, CoherencePolicy

DEFAULT_STAGES = (
    "toy.prefilter",
    "toy.spin_physics",
    "toy.couplings",
    "toy.gates",
    "toy.cell_noise",
    "toy.surface_code",
    "toy.cost",
)


class _Settings(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


class ToyQECSettings(_Settings):
    threshold: float = Field(default=0.01, gt=0, lt=1)
    prefactor: float = Field(default=0.1, gt=0)
    max_logical_error: float = Field(default=0.5, gt=0, le=0.5)
    d_max: int = Field(default=51, ge=3)
    target_logical_error_per_round: float = Field(default=1e-6, gt=0, lt=1)
    target_statistic: Literal["median", "p84", "p97.5"] = "p84"
    weights: ToyNoiseWeights = ToyNoiseWeights()


class ToyPhysicsSettings(_Settings):
    stages: tuple[str, ...] = DEFAULT_STAGES
    coherence_policy: CoherencePolicy = "hahn"
    temperature_tolerance: float = Field(
        default=0.01,
        gt=0,
        description="Relative mismatch tolerated before coherence is extrapolated.",
    )
    temperature_extrapolation_gsd: float = Field(
        default=3.0, ge=1.0, description="Uncertainty inflation when extrapolating without a model."
    )
    hyperfine_selective_pulse_factor: float = Field(default=1.0, gt=0)
    zfs_warning_ratio: float = Field(default=0.1, gt=0)
    metrics: tuple[str, ...] = tuple(COHERENCE_METRICS)
    early_stop: bool = False
    qec: ToyQECSettings = ToyQECSettings()


class ToyCostSettings(_Settings):
    provenance: dict[str, Any] = Field(
        default_factory=lambda: {"source_type": "toy", "notes": "toy cost assumption"},
        description="Default provenance for shorthand estimates in this block.",
    )
    cooling_classes: tuple[CoolingClass, ...]
    hot_side_temperature_K: float = 300.0
    distance_source: Literal["fixed", "required"] = "fixed"
    missing_input_policy: Literal["nan", "zero"] = "nan"
    complexity_per_material_kind: float = 0.5
    complexity_placement_penalty_per_rank: float = 1.0
    assume_reconfigurable_yield: bool = True


def load_cost_settings(data: dict[str, Any]) -> ToyCostSettings:
    """Validate cost settings, using their own ``provenance`` block for shorthand estimates."""
    from alphaqchip.core.estimate import estimate_context
    from alphaqchip.core.provenance import Provenance

    prov = Provenance.model_validate(data.get("provenance", {"source_type": "toy"}))
    return ToyCostSettings.model_validate(data, context=estimate_context(prov))
