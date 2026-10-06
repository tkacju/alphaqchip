"""Configuration of the layout agent (``configs/layout/*.yaml``, group ``layout``).

Plain pydantic; importing it needs no torch, so the CLI and the config schema
work on a base install. Everything that trains needs the ``layout`` extra.
"""

from __future__ import annotations

from typing import Any

from pydantic import BaseModel, ConfigDict, Field, field_validator


class _Cfg(BaseModel):
    model_config = ConfigDict(extra="forbid")


class LayoutDesign(_Cfg):
    """One design to lay out: an architecture option, optional builder overrides and the
    direction of the chip's magnetic field (unit vector; chip plane = xy)."""

    architecture: str
    overrides: dict[str, Any] = Field(
        default_factory=dict, description="builder overrides, as in a search genome"
    )
    field_direction: tuple[float, float, float] | None = Field(
        default=None,
        description="null: every in-plane pair at the design's declared angle to the field",
    )
    temperature: float | str | None = Field(
        default=None, description="operating temperature; null: the configuration's scenario"
    )
    min_spacing: str | None = Field(
        default=None,
        description="closest allowed cell distance, e.g. '1.0 nm' (the size of a molecule); "
        "null: layout.min_spacing_fraction x the design pitch",
    )
    label: str | None = None

    @property
    def name(self) -> str:
        if self.label:
            return self.label
        field = (
            ""
            if self.field_direction is None
            else "@B" + ",".join(f"{x:g}" for x in self.field_direction)
        )
        return self.architecture + field


class CanvasConfig(_Cfg):
    grid_per_spacing: int = Field(default=4, ge=1, description="grid cells per minimum spacing")
    canvas_factor: float = Field(
        default=1.6, gt=1.0, description="canvas side / extent of the regular patch"
    )
    max_grid: int = Field(default=128, ge=8, description="cap on the grid size G (G x G)")
    reach_pitches: float = Field(
        default=3.0,
        gt=0.0,
        description="a cell must lie within this many reference pitches of a placed partner",
    )


class ModelConfig(_Cfg):
    hidden: int = Field(default=32, ge=4, description="graph embedding size (paper: 32)")
    gnn_layers: int = Field(default=3, ge=1)
    conv_channels: int = Field(default=32, ge=4)
    dilations: list[int] = Field(default_factory=lambda: [1, 2, 4, 8])
    coupling_prior: float = Field(
        default=4.0,
        description="initial logit weight of the weakest-partner-coupling map (0: none)",
    )


class PPOConfig(_Cfg):
    iterations: int = Field(default=200, ge=0)
    envs: int = Field(default=64, ge=2, description="parallel episodes per iteration")
    epochs: int = Field(default=4, ge=1)
    minibatches: int = Field(default=4, ge=1)
    clip: float = Field(default=0.2, gt=0.0)
    lr: float = Field(default=3e-4, gt=0.0)
    gae_lambda: float = Field(default=0.95, ge=0.0, le=1.0)
    entropy: float = Field(default=0.01, ge=0.0)
    entropy_final: float = Field(default=0.001, ge=0.0)
    value_coef: float = Field(default=0.5, ge=0.0)
    max_grad_norm: float = Field(default=0.5, gt=0.0)
    target_kl: float | None = Field(
        default=0.05, gt=0.0, description="stop an update's epochs early above this KL"
    )
    randomize_physics: float = Field(
        default=0.0, ge=0.0, le=1.0, description="probability of a randomised netlist variant"
    )
    max_forward_batch: int = Field(
        default=512, ge=1, description="samples per forward/backward pass in updates"
    )


class PretrainConfig(_Cfg):
    netlists: int = Field(default=8, ge=1, description="randomised variants per design")
    placements: int = Field(default=512, ge=8, description="labelled placements per variant")
    epochs: int = Field(default=30, ge=1)
    batch_size: int = Field(default=256, ge=8)
    lr: float = Field(default=1e-3, gt=0.0)
    validation_fraction: float = Field(default=0.1, gt=0.0, lt=0.5)


class BaselineConfig(_Cfg):
    lattice_samples: int = Field(default=2048, ge=16)
    lattice_rounds: int = Field(default=3, ge=0)
    anneal_chains: int = Field(default=32, ge=1)
    anneal_steps: int = Field(default=10000, ge=0)
    random_samples: int = Field(default=64, ge=1)


class EvaluationConfig(_Cfg):
    samples: int = Field(default=64, ge=1, description="sampled rollouts per netlist")
    finetune_iterations: int = Field(default=0, ge=0)
    refine_steps: int = Field(default=2000, ge=0, description="annealing polish of the agent")


class LayoutConfig(_Cfg):
    name: str = "default"
    description: str = ""
    designs: list[LayoutDesign] = Field(default_factory=list, description="training netlists")
    eval_designs: list[LayoutDesign] = Field(
        default_factory=list, description="held-out netlists (empty: the training designs)"
    )
    distances: list[int] = Field(default_factory=lambda: [3])
    eval_distances: list[int] = Field(default_factory=list, description="empty: distances")
    crosstalk_suppression: float = Field(
        default=1e-3, ge=0.0, le=1.0, description="TOY residual of always-on ZZ after decoupling"
    )
    min_spacing_fraction: float = Field(default=0.5, gt=0.0, le=1.0)
    area_weight: float = Field(default=0.1, ge=0.0)
    n_samples: int = Field(default=256, ge=8, description="Monte Carlo samples per design")
    device: str = Field(default="auto", description="auto | cpu | cuda | cuda:1 | mps")
    seed: int | None = None
    checkpoint_every: int = Field(default=10, ge=1)
    resume: str | None = Field(
        default=None, description="checkpoint file, run directory, or 'auto' (scratch latest)"
    )
    encoder: str | None = Field(default=None, description="pre-trained encoder checkpoint")
    policy: str | None = Field(default=None, description="trained policy for evaluate")
    layout_file: str | None = Field(default=None, description="layout JSON for verify")
    search_run: str | None = Field(
        default=None,
        description="architecture-search run directory: lay out its designs nearest to threshold",
    )
    search_top: int = Field(default=5, ge=1, description="designs taken from search_run")
    search_train: bool = Field(
        default=False, description="also train on the search designs (default: zero-shot only)"
    )
    canvas: CanvasConfig = CanvasConfig()
    model: ModelConfig = ModelConfig()
    ppo: PPOConfig = PPOConfig()
    pretrain: PretrainConfig = PretrainConfig()
    baselines: BaselineConfig = BaselineConfig()
    evaluation: EvaluationConfig = EvaluationConfig()

    @field_validator("distances", "eval_distances")
    @classmethod
    def _odd(cls, values: list[int]) -> list[int]:
        for d in values:
            if d < 3 or d % 2 == 0:
                raise ValueError(f"code distances must be odd and >= 3, got {d}")
        return values

    def test_designs(self) -> list[LayoutDesign]:
        return self.eval_designs or self.designs

    def test_distances(self) -> list[int]:
        return self.eval_distances or self.distances
