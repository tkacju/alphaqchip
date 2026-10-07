"""Hierarchical configuration: Hydra compose API + typed (pydantic) validation.

The CLI composes ``configs/<profile>.yaml`` (``local`` or ``hpc``) with
Hydra-style overrides such as ``architecture=fullerene/full_15n_c60
temperature=300``. We use Hydra's *compose* API rather than ``@hydra.main`` so
the working directory, logging and argv stay under our control (important in
SLURM arrays). The resolved config is validated into :class:`AppConfig` and its
hash is recorded in every run record.

Config directory resolution: explicit argument > ``$ALPHAQCHIP_CONFIG_DIR`` >
``<repo>/configs`` (editable install) > ``./configs``.
"""

from __future__ import annotations

import os
from collections.abc import Sequence
from functools import lru_cache
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from alphaqchip.architectures.base import ArchitectureConfig
from alphaqchip.campaign.config import CampaignConfig
from alphaqchip.core.constraints import Constraint
from alphaqchip.core.enums import OptimizationTarget
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance, config_hash
from alphaqchip.core.units import parse_quantity_string, require_dimension
from alphaqchip.evaluation.settings import (
    ToyCostSettings,
    ToyPhysicsSettings,
    ToyScalingSettings,
    load_cost_settings,
    load_scaling_settings,
)
from alphaqchip.hpc.slurm import SlurmJobSpec
from alphaqchip.layout.config import LayoutConfig
from alphaqchip.optimization.acquisition import AcquisitionName
from alphaqchip.optimization.objectives import Objective
from alphaqchip.optimization.search_space import SearchSpace

CONFIG_DIR_ENV = "ALPHAQCHIP_CONFIG_DIR"
REPO_CONFIG_DIR = Path(__file__).resolve().parents[2] / "configs"


class ConfigError(ValueError):
    pass


class _Cfg(BaseModel):
    model_config = ConfigDict(extra="forbid")


class SamplingConfig(_Cfg):
    n_samples: int = Field(default=256, ge=8)
    unknown_uncertainty_gsd: float | None = Field(default=None, ge=1.0)


class PathsConfig(_Cfg):
    data: str
    scratch: str
    results: str


class RunConfig(_Cfg):
    name: str | None = None
    write_artifacts: bool = True
    plot: bool = True
    resume: str | None = Field(
        default=None, description="Run directory to resume (search checkpoints)."
    )


class TargetSpec(_Cfg):
    """Objectives and constraint groups of one optimisation target (configs/common/targets.yaml)."""

    description: str = ""
    objectives: list[Objective]
    constraint_groups: list[str] = Field(default_factory=list)


class SearchConfig(_Cfg):
    name: str
    description: str = ""
    strategy: Literal["seed_grid", "nsga2", "mobo", "random"]
    scenario_temperature: float | str | None = Field(
        default=None, description="Operating temperature for all candidates (K); null = native."
    )
    seeds: list[str] = Field(default_factory=list, description="seed_grid: architecture options")
    distances: list[int] = Field(
        default_factory=list, description="seed_grid: code distances to scan"
    )
    space: SearchSpace | None = None
    population_size: int = Field(default=24, ge=4)
    generations: int = Field(default=10, ge=0)
    crossover_rate: float = Field(default=0.9, ge=0, le=1)
    mutation_rate: float = Field(default=0.3, ge=0, le=1)
    workers: int = Field(
        default=1,
        ge=1,
        description="processes evaluating candidates in parallel (identical results for any "
        "value; each worker loads the configuration once)",
    )
    proposal_tries: int = Field(
        default=20,
        ge=1,
        description="nsga2: proposals per new genome until one can be built (1: evaluate "
        "unbuildable genomes as invalid); rejected proposals are reported by reason",
    )
    pool_size: int = Field(default=512, ge=8)
    batch_size: int = Field(default=8, ge=1)
    iterations: int = Field(default=8, ge=0)
    n_initial: int = Field(default=16, ge=2)
    ensemble_members: int = Field(default=8, ge=2)
    acquisition: AcquisitionName = "ei"
    budget: int = Field(default=64, ge=1, description="random strategy: number of evaluations")
    n_samples: int | None = Field(default=None, ge=8)
    keep_samples: bool = True
    target: OptimizationTarget = Field(
        default=OptimizationTarget.SCALABLE_ARCHITECTURE,
        description="Which target's objectives and constraints the search uses.",
    )
    targets: dict[OptimizationTarget, TargetSpec] = Field(default_factory=dict)
    constraint_groups: dict[str, list[Constraint]] = Field(default_factory=dict)
    objectives: list[Objective] = Field(
        default_factory=list, description="Explicit objectives (default: from `target`)."
    )
    constraints: list[Constraint] = Field(
        default_factory=list, description="Explicit constraints (default: from `target`)."
    )
    feasibility_probability: float | None = Field(
        default=None,
        gt=0.0,
        le=1.0,
        description="Joint chance constraint: P(all hard constraints hold) must reach this value.",
    )

    @field_validator("distances")
    @classmethod
    def _odd(cls, values: list[int]) -> list[int]:
        bad = [d for d in values if d < 3 or d % 2 == 0]
        if bad:
            raise ValueError(f"surface-code distances must be odd and >= 3: {bad}")
        return values

    @model_validator(mode="after")
    def _resolve_target(self) -> SearchConfig:
        for spec in self.targets.values():
            unknown = [g for g in spec.constraint_groups if g not in self.constraint_groups]
            if unknown:
                raise ValueError(f"unknown constraint groups {unknown}")
        if self.targets:
            if self.target not in self.targets:
                raise ValueError(f"target {self.target.value!r} not defined in `targets`")
            if not self.objectives:
                self.objectives = list(self.targets[self.target].objectives)
            if not self.constraints:
                self.constraints = self.target_constraints(self.target)
        if not self.objectives:
            raise ValueError("no objectives: give `objectives` or `targets` with a `target`")
        return self

    def target_objectives(self, target: OptimizationTarget) -> list[Objective]:
        return list(self.targets[target].objectives)

    def target_constraints(self, target: OptimizationTarget) -> list[Constraint]:
        groups = self.targets[target].constraint_groups
        return [c for g in groups for c in self.constraint_groups[g]]

    def constraint_sets(self) -> dict[str, list[Constraint]]:
        """Constraints of every defined target (per-target feasibility in reports)."""
        return {t.value: self.target_constraints(t) for t in self.targets}


class ExperimentConfig(_Cfg):
    name: str
    description: str = ""
    status: Literal["ready", "placeholder", "requires_data"] = "placeholder"
    notes: list[str] = Field(default_factory=list)
    output_name: str | None = None


class AppConfig(_Cfg):
    profile: str
    seed: int
    temperature: float | str | None = None
    sampling: SamplingConfig
    paths: PathsConfig
    run: RunConfig = RunConfig()
    architecture: ArchitectureConfig
    physics: ToyPhysicsSettings
    cost: ToyCostSettings
    scaling: ToyScalingSettings = ToyScalingSettings()
    search: SearchConfig
    slurm: SlurmJobSpec = SlurmJobSpec()
    experiment: ExperimentConfig | None = None
    layout: LayoutConfig | None = None
    campaign: CampaignConfig | None = None

    @field_validator("cost", mode="before")
    @classmethod
    def _cost(cls, value: Any) -> Any:
        return load_cost_settings(value) if isinstance(value, dict) else value

    @field_validator("scaling", mode="before")
    @classmethod
    def _scaling(cls, value: Any) -> Any:
        return load_scaling_settings(value) if isinstance(value, dict) else value

    def scenario_temperature(self) -> Estimate | None:
        """Global ``temperature`` override, else the search's scenario temperature, else None."""
        raw = self.temperature if self.temperature is not None else self.search.scenario_temperature
        return parse_temperature(raw)


def parse_temperature(raw: float | str | None) -> Estimate | None:
    if raw is None:
        return None
    if isinstance(raw, int | float):
        value, unit = float(raw), "K"
    else:
        value, unit = parse_quantity_string(str(raw))
        unit = unit or "K"
    require_dimension(unit, "K", "temperature")
    return Estimate.exact(
        value, unit, Provenance.design("scenario temperature (configuration)")
    ).to("K")


def find_config_dir(explicit: str | Path | None = None) -> Path:
    candidates = [explicit, os.environ.get(CONFIG_DIR_ENV), REPO_CONFIG_DIR, Path.cwd() / "configs"]
    for cand in candidates:
        if cand and (Path(cand) / "base.yaml").is_file():
            return Path(cand).resolve()
    raise ConfigError(
        "configuration directory not found; set ALPHAQCHIP_CONFIG_DIR or run from the "
        "repository root"
    )


def compose(
    overrides: Sequence[str] = (), profile: str = "local", config_dir: str | Path | None = None
) -> dict[str, Any]:
    """Compose and resolve the configuration into a plain dict."""
    from hydra import compose as hydra_compose
    from hydra import initialize_config_dir
    from hydra.errors import HydraException
    from omegaconf import OmegaConf
    from omegaconf.errors import OmegaConfBaseException

    directory = find_config_dir(config_dir)
    try:
        with initialize_config_dir(
            config_dir=str(directory), version_base=None, job_name="alphaqchip"
        ):
            cfg = hydra_compose(config_name=profile, overrides=list(overrides))
        resolved = OmegaConf.to_container(cfg, resolve=True, throw_on_missing=True)
    except (HydraException, OmegaConfBaseException) as exc:
        raise ConfigError(str(exc).strip()) from exc
    if not isinstance(resolved, dict):
        raise ConfigError("composed configuration is not a mapping")
    return {str(k): v for k, v in resolved.items()}


def load_config(
    overrides: Sequence[str] = (), profile: str = "local", config_dir: str | Path | None = None
) -> tuple[AppConfig, dict[str, Any]]:
    raw = compose(overrides, profile, config_dir)
    try:
        return AppConfig.model_validate(raw), raw
    except ValueError as exc:
        raise ConfigError(f"invalid configuration: {exc}") from exc


@lru_cache(maxsize=128)
def _architecture_cached(option: str, profile: str, config_dir: str) -> ArchitectureConfig:
    raw = compose([f"architecture={option}"], profile, config_dir)
    return ArchitectureConfig.model_validate(raw["architecture"])


def load_architecture(
    option: str, profile: str = "local", config_dir: str | Path | None = None
) -> ArchitectureConfig:
    """Compose a single architecture option (used by searches over several families)."""
    return _architecture_cached(option, profile, str(find_config_dir(config_dir)))


def list_options(group: str, config_dir: str | Path | None = None) -> list[str]:
    root = find_config_dir(config_dir) / group
    return sorted(str(p.relative_to(root).with_suffix("")) for p in root.rglob("*.yaml"))


def hash_of(raw: dict[str, Any]) -> str:
    return config_hash(raw)
