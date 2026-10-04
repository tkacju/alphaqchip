"""Evaluation pipeline: stages ordered as a DAG by capability tags.

``Pipeline.evaluate`` runs all stages on one shared Monte Carlo context and
returns a :class:`CandidateEvaluation` with objectives, constraint outcomes,
toy status and the weakest fidelity of any output. With ``early_stop`` the
pipeline stops after the first stage that makes a hard constraint fail, so
expensive later stages (DFT, open-system simulation) are skipped for
candidates already known to be infeasible.
"""

from __future__ import annotations

import time
from collections.abc import Sequence
from typing import Protocol

import numpy as np

from alphaqchip.core.constraints import (
    Constraint,
    evaluate_constraints,
    is_feasible,
    total_violation,
)
from alphaqchip.core.enums import ConstraintSeverity, FidelityLevel
from alphaqchip.core.models import Candidate
from alphaqchip.evaluation.context import EvaluationContext, rng_for
from alphaqchip.evaluation.interfaces import (
    CandidateEvaluation,
    EvaluationResult,
    Evaluator,
    run_stage,
)


class PipelineError(RuntimeError):
    pass


class ObjectiveLike(Protocol):
    @property
    def name(self) -> str: ...

    @property
    def quantity(self) -> str: ...


def topological_order(stages: Sequence[Evaluator]) -> list[Evaluator]:
    """Kahn's algorithm on capability tags; stable with respect to the given order."""
    providers: dict[str, list[int]] = {}
    for idx, stage in enumerate(stages):
        for cap in stage.provides:
            providers.setdefault(cap, []).append(idx)
    for stage in stages:
        missing = [cap for cap in stage.requires if cap not in providers]
        if missing:
            raise PipelineError(f"stage {stage.name!r} requires {missing} which no stage provides")
    deps = {
        i: {p for cap in s.requires for p in providers[cap] if p != i} for i, s in enumerate(stages)
    }
    order: list[int] = []
    remaining = set(range(len(stages)))
    while remaining:
        ready = sorted(i for i in remaining if deps[i] <= set(order))
        if not ready:
            raise PipelineError(
                "cyclic stage dependencies: " + ", ".join(stages[i].name for i in remaining)
            )
        order.append(ready[0])
        remaining.remove(ready[0])
    return [stages[i] for i in order]


class Pipeline:
    def __init__(
        self, stages: Sequence[Evaluator], *, name: str = "pipeline", early_stop: bool = False
    ) -> None:
        if not stages:
            raise PipelineError("a pipeline needs at least one stage")
        self.stages = topological_order(stages)
        self.name = name
        self.early_stop = early_stop

    @property
    def fidelity(self) -> FidelityLevel:
        return min(s.fidelity for s in self.stages)

    def evaluate(
        self,
        candidate: Candidate,
        *,
        n_samples: int = 256,
        seed: int = 0,
        objectives: Sequence[ObjectiveLike] = (),
        constraints: Sequence[Constraint] = (),
        unknown_gsd: float | None = None,
        keep_samples: bool = False,
    ) -> CandidateEvaluation:
        start = time.perf_counter()
        ctx = EvaluationContext(
            candidate, n_samples, rng_for(candidate.physics_hash(), seed), unknown_gsd
        )
        results: list[EvaluationResult] = []
        stopped = False
        hard = [c for c in constraints if c.severity is ConstraintSeverity.HARD]
        for index, stage in enumerate(self.stages):
            results.append(run_stage(stage, ctx))
            if self.early_stop and index < len(self.stages) - 1 and hard:
                available = {c.quantity for c in hard if c.quantity in ctx.outputs}
                checks = evaluate_constraints(
                    [c for c in hard if c.quantity in available], ctx.estimates(available)
                )
                if not is_feasible(checks):
                    ctx.flag(f"early stop after {stage.name}: hard constraint violated")
                    stopped = True
                    break
        outputs = ctx.estimates()
        outcomes = evaluate_constraints(constraints, outputs)
        objective_estimates = {
            o.name: outputs[o.quantity] for o in objectives if o.quantity in outputs
        }
        informative = [e for e in outputs.values() if not e.provenance.is_neutral]
        evaluation = CandidateEvaluation(
            candidate_id=candidate.id,
            candidate_name=candidate.name,
            family=candidate.family,
            physics_hash=candidate.physics_hash(),
            seed=seed,
            n_samples=n_samples,
            pipeline=self.name,
            results=results,
            outputs=outputs,
            objectives=objective_estimates,
            constraints=outcomes,
            feasible=is_feasible(outcomes),
            total_violation=total_violation(outcomes),
            contains_toy=any(e.contains_toy for e in outputs.values()) or candidate.contains_toy,
            min_fidelity=min((e.fidelity for e in informative), default=self.fidelity),
            flags=list(ctx.flags),
            stopped_early=stopped,
            walltime_s=time.perf_counter() - start,
        )
        if keep_samples:
            evaluation.attach_samples(
                {
                    o.quantity: ctx.get(o.quantity).copy()
                    for o in objectives
                    if o.quantity in ctx.outputs
                }
            )
        return evaluation


def nominal(evaluation: CandidateEvaluation, key: str, unit: str | None = None) -> float:
    est = evaluation.outputs.get(key)
    return float("nan") if est is None else est.statistic("median", unit)


def finite_or_nan(values: Sequence[float]) -> np.ndarray:
    return np.array([v if np.isfinite(v) else np.nan for v in values], dtype=float)
