"""Configuration of discovery campaigns (``configs/campaign/*.yaml``, group ``campaign``)."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field


class _Cfg(BaseModel):
    model_config = ConfigDict(extra="forbid")


class ScreenConfig(_Cfg):
    search: str = Field(
        default="room_temperature_discovery", description="search option that screens the space"
    )
    overrides: list[str] = Field(
        default_factory=list, description="Hydra overrides of that search (search.generations=5)"
    )
    runs: list[str] = Field(
        default_factory=list,
        description="existing search run directories (e.g. array shards) to merge instead of "
        "screening again; glob patterns allowed",
    )


class SelectConfig(_Cfg):
    top_k: int = Field(default=12, ge=1)
    mode: Literal["pareto", "rank"] = Field(
        default="pareto",
        description="pareto: constrained non-dominated fronts over the search's primary "
        "objectives (infeasible designs with their total violation as one more objective), "
        "rank_by orders a front; rank: rank_by alone",
    )
    rank_by: str = Field(default="out.qec.p_eff_over_threshold", description="evaluation column")
    ascending: bool = True
    per_class: int = Field(
        default=2, ge=1, description="at most this many finalists per role assignment (diversity)"
    )
    platforms: list[str] = Field(
        default_factory=list,
        description="only designs whose roles all use these platforms (e.g. the ones with "
        "sourced physics); empty: any",
    )
    pool: int = Field(
        default=2000,
        ge=10,
        description="designs entering the Pareto sort (O(n^2) memory): the searches' final "
        "sets first, then the best by rank_by",
    )


class EscalateConfig(_Cfg):
    resolvers: list[str] = Field(
        default_factory=lambda: ["circuit_qec", "cce_bath", "layout", "dft_hyperfine"],
        description="resolvers the planner may use",
    )
    run_local: bool = Field(default=True, description="run available local resolvers in place")
    n_samples: int = Field(default=256, ge=8)


class ResourcesConfig(_Cfg):
    """What this run may use. Work for other resources is planned with its command."""

    gpu: Literal["auto", "yes", "no"] = "auto"
    hpc: bool = Field(
        default=False, description="a SLURM cluster takes the HPC jobs (listed, not submitted)"
    )
    qpu: bool = Field(default=False, description="no QPU backend is implemented yet")


class CampaignConfig(_Cfg):
    name: str = "base"
    description: str = ""
    screen: ScreenConfig = ScreenConfig()
    select: SelectConfig = SelectConfig()
    escalate: EscalateConfig = EscalateConfig()
    resources: ResourcesConfig = ResourcesConfig()
