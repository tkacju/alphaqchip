"""Evaluate one candidate with a configured pipeline."""

from __future__ import annotations

from collections.abc import Sequence

from alphaqchip.core.constraints import Constraint
from alphaqchip.core.models import Candidate
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.evaluation.pipeline import ObjectiveLike, Pipeline
from alphaqchip.evaluation.settings import ToyCostSettings, ToyPhysicsSettings
from alphaqchip.evaluation.toy_stages import build_toy_stages


def build_pipeline(
    physics: ToyPhysicsSettings, cost: ToyCostSettings, name: str = "toy-F0"
) -> Pipeline:
    """The built-in toy pipeline. Higher-fidelity stages will be selectable per config."""
    return Pipeline(build_toy_stages(physics, cost), name=name, early_stop=physics.early_stop)


def evaluate_candidate(
    candidate: Candidate,
    pipeline: Pipeline,
    *,
    n_samples: int,
    seed: int,
    objectives: Sequence[ObjectiveLike] = (),
    constraints: Sequence[Constraint] = (),
    unknown_gsd: float | None = None,
    keep_samples: bool = False,
    feasibility_probability: float | None = None,
) -> CandidateEvaluation:
    return pipeline.evaluate(
        candidate,
        n_samples=n_samples,
        seed=seed,
        objectives=objectives,
        constraints=constraints,
        unknown_gsd=unknown_gsd,
        keep_samples=keep_samples,
        feasibility_probability=feasibility_probability,
    )
