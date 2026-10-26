"""Typed settings of the built-in toy evaluators (loaded from configs/physics and configs/cost)."""

from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from alphaqchip.core.estimate import (
    CostEstimate,
    PowerEstimate,
    ProbabilityEstimate,
    TimeEstimate,
    estimate_context,
)
from alphaqchip.core.provenance import Provenance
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
    "toy.scaling",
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


class CircuitQECSettings(_Settings):
    """Circuit-level surface-code calibration (stage ``circuit.surface_code``)."""

    distances: tuple[int, int] = Field(default=(3, 5), description="pair to bracket and fit")
    design_distances: tuple[int, ...] = (3, 5, 7)
    max_shots: int = Field(default=100_000, ge=100)
    target_errors: int = Field(default=200, ge=10)
    fit_scales: tuple[float, ...] = (0.25, 0.5)
    max_bracket_steps: int = Field(default=8, ge=2)
    seed: int = 0
    bases: tuple[Literal["z", "x"], ...] = Field(
        default=("z",),
        description="memory bases to calibrate; the threshold is the lowest of them (a qubit "
        "must keep both X and Z information; biased idle noise hits one basis harder)",
    )

    @model_validator(mode="after")
    def _distances(self) -> CircuitQECSettings:
        for d in (*self.distances, *self.design_distances):
            if d < 3 or d % 2 == 0:
                raise ValueError(f"surface-code distances must be odd and >= 3, got {d}")
        if self.distances[0] >= self.distances[1]:
            raise ValueError("distances must be (smaller, larger)")
        return self

    def calibration(self) -> Any:
        from alphaqchip.qec.calibration import CalibrationSettings

        return CalibrationSettings(**self.model_dump(exclude={"bases"}))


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
    hyperfine_telegraph_dephasing: bool = Field(
        default=True,
        description="Add the dephasing of nuclear spins by random flips of their hyperfine-"
        "coupled electron (Kubo-Anderson telegraph model, electron flips at 1/(2 T1)).",
    )
    electron_telegraph_dephasing: bool = Field(
        default=False,
        description="Add the dephasing of an electron spin by random flips (at 1/(2 T1)) of "
        "another electron spin coupled to it inside the cell with a given coupling strength "
        "(telegraph model, as for nuclei and their hyperfine-coupled electron).",
    )
    neighbour_flip_dephasing: bool = Field(
        default=False,
        description="Add to the data qubit's idle error per round the dephasing by random "
        "spin flips (at 1/(2 T1)) of the identical spins of neighbouring cells, coupled by the "
        "cell lattice's dipolar couplings (square lattice, field along its normal).",
    )
    zfs_warning_ratio: float = Field(default=0.1, gt=0)
    strict: bool = Field(
        default=False,
        description="Strict (placeholder-free) evaluation, alphaqchip.strict: the cell-noise "
        "composition (independent errors, standard round schedule) is a stated model "
        "assumption rather than a TOY rule; every other TOY rule still taints its outputs.",
    )
    metrics: tuple[str, ...] = tuple(COHERENCE_METRICS)
    early_stop: bool = False
    qec: ToyQECSettings = ToyQECSettings()
    circuit_qec: CircuitQECSettings = CircuitQECSettings()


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
    prov = Provenance.model_validate(data.get("provenance", {"source_type": "toy"}))
    return ToyCostSettings.model_validate(data, context=estimate_context(prov))


class ScalingRates(_Settings):
    """TOY per-channel cost and power, calibration time and shared-line fault rate."""

    control_line_cost: CostEstimate
    control_line_power: PowerEstimate
    readout_channel_cost: CostEstimate
    readout_channel_power: PowerEstimate
    module_cost: CostEstimate
    link_cost: CostEstimate
    link_power: PowerEstimate
    calibration_time_per_parameter: TimeEstimate
    shared_line_fault_per_round: ProbabilityEstimate


_TOY_RATES = {
    "control_line_cost": "50 USD x/ 3",
    "control_line_power": "0.5 W x/ 3",
    "readout_channel_cost": "200 USD x/ 3",
    "readout_channel_power": "1 W x/ 3",
    "module_cost": "2000 USD x/ 3",
    "link_cost": "500 USD x/ 3",
    "link_power": "0.2 W x/ 3",
    "calibration_time_per_parameter": "1 s x/ 3",
    "shared_line_fault_per_round": "1e-9 x/ 10",
}


def _toy_rates() -> ScalingRates:
    prov = Provenance.toy("toy scaling assumption - not sourced")
    return ScalingRates.model_validate(_TOY_RATES, context=estimate_context(prov))


class ToyScalingSettings(_Settings):
    """Settings of the ``toy.scaling`` stage (configs/scaling/toy.yaml)."""

    provenance: dict[str, Any] = Field(
        default_factory=lambda: {"source_type": "toy", "notes": "toy scaling assumption"},
        description="Default provenance for shorthand estimates in this block.",
    )
    physical_sizes: tuple[int, ...] = (10, 100, 1000)
    logical_sizes: tuple[int, ...] = (10, 100, 1000)
    physical_fit_range: tuple[int, int] = (10, 1_000_000)
    logical_fit_range: tuple[int, int] = (1, 10_000)
    fit_points: int = Field(default=17, ge=6)
    logical_target_policy: Literal["processor_budget", "per_qubit"] = Field(
        default="processor_budget",
        description="processor_budget: per-logical-qubit target = single-qubit target / L",
    )
    routing: Literal["litinski_compact", "litinski_intermediate", "none"] = "litinski_intermediate"
    distance_iterations: int = Field(default=4, ge=1)
    power_density_limit_W_per_cm2: float = Field(default=10.0, gt=0)
    min_module_yield: float = Field(default=0.5, gt=0, le=1)
    rates: ScalingRates = Field(default_factory=_toy_rates)

    @property
    def reference_logical_size(self) -> int:
        return max(self.logical_sizes)


def load_scaling_settings(data: dict[str, Any]) -> ToyScalingSettings:
    prov = Provenance.model_validate(data.get("provenance", {"source_type": "toy"}))
    return ToyScalingSettings.model_validate(data, context=estimate_context(prov))
