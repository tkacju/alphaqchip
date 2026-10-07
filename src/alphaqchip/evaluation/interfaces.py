"""Evaluator protocol and evaluation result types.

Every physics evaluator, from a closed-form toy model (F0) to an open-system
spin-bath simulation (F5) or an experimental measurement (F6), exposes:

* ``evaluate(candidate) -> EvaluationResult`` (standalone use)
* ``fidelity`` (method class), ``is_toy``, ``estimated_compute_cost(candidate)``
* uncertainty and provenance on every output (outputs are Estimates)
* ``requires`` / ``provides`` capability tags, used to order a pipeline as a DAG

Inside a :class:`~alphaqchip.evaluation.pipeline.Pipeline`, stages share one
Monte Carlo context through :meth:`MonteCarloEvaluator.run`.
"""

from __future__ import annotations

import time
from abc import ABC, abstractmethod
from collections.abc import Mapping
from typing import Any, ClassVar, Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, PrivateAttr

from alphaqchip.core.constraints import ConstraintOutcome
from alphaqchip.core.enums import ArchitectureFamily, FidelityLevel
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.models import Candidate
from alphaqchip.cost.compute_cost import NEGLIGIBLE, ComputeCost
from alphaqchip.evaluation.context import EvaluationContext, ProducerInfo, rng_for

FloatArray = npt.NDArray[np.float64]


class EvaluationResult(BaseModel):
    model_config = ConfigDict(frozen=True)

    evaluator: str
    evaluator_version: str
    fidelity: FidelityLevel
    is_toy: bool
    outputs: dict[str, Estimate]
    flags: list[str] = Field(default_factory=list)
    diagnostics: dict[str, Any] = Field(default_factory=dict)
    estimated_compute_cost: ComputeCost = NEGLIGIBLE
    walltime_s: float = 0.0


class CandidateEvaluation(BaseModel):
    """Everything known about one candidate after a pipeline run."""

    model_config = ConfigDict(frozen=True)

    candidate_id: str
    candidate_name: str
    family: ArchitectureFamily
    physics_hash: str
    seed: int
    n_samples: int
    pipeline: str
    results: list[EvaluationResult]
    outputs: dict[str, Estimate]
    objectives: dict[str, Estimate]
    constraints: list[ConstraintOutcome]
    feasible: bool
    total_violation: float
    feasibility_probability: float | None = None
    target_feasibility: dict[str, float] = Field(
        default_factory=dict, description="P(all hard constraints of each target hold)."
    )
    platforms: dict[str, str] = Field(
        default_factory=dict,
        description="Quantum function -> platform performing it (Candidate.role_platforms).",
    )
    contains_toy: bool
    min_fidelity: FidelityLevel
    flags: list[str]
    stopped_early: bool = False
    walltime_s: float = 0.0

    _samples: dict[str, FloatArray] = PrivateAttr(default_factory=dict)

    @property
    def objective_samples(self) -> dict[str, FloatArray]:
        """Raw Monte Carlo samples of objective quantities (in memory only, not serialised)."""
        return self._samples

    def attach_samples(self, samples: dict[str, FloatArray]) -> None:
        self._samples = samples

    @property
    def cell_platforms(self) -> list[str]:
        """Platforms performing functions inside the cell (all roles but the interconnect)."""
        roles = {k: v for k, v in self.platforms.items() if k != "interconnect"}
        return sorted(set(roles.values()) - {"none"})

    @property
    def heterogeneous(self) -> bool:
        """Two or more platforms share the cell's quantum functions."""
        return len(self.cell_platforms) > 1


@runtime_checkable
class Evaluator(Protocol):
    @property
    def name(self) -> str: ...

    @property
    def version(self) -> str: ...

    @property
    def fidelity(self) -> FidelityLevel: ...

    @property
    def is_toy(self) -> bool: ...

    @property
    def requires(self) -> frozenset[str]: ...

    @property
    def provides(self) -> frozenset[str]: ...

    def estimated_compute_cost(self, candidate: Candidate) -> ComputeCost: ...

    def run(self, ctx: EvaluationContext) -> None: ...

    def evaluate(
        self,
        candidate: Candidate,
        upstream: Mapping[str, Estimate] | None = None,
        *,
        n_samples: int = 256,
        seed: int = 0,
    ) -> EvaluationResult: ...


class MonteCarloEvaluator(ABC):
    """Base class for vectorised Monte Carlo stages."""

    name: ClassVar[str]
    version: ClassVar[str] = "0.1"
    fidelity: ClassVar[FidelityLevel] = FidelityLevel.F0_EMPIRICAL
    is_toy: ClassVar[bool] = True
    requires: ClassVar[frozenset[str]] = frozenset()
    provides: ClassVar[frozenset[str]] = frozenset()

    def producer(self) -> ProducerInfo:
        return ProducerInfo(self.name, self.version, self.fidelity, self.is_toy)

    def exact_producer(self) -> ProducerInfo:
        """Producer for outputs that a (toy) stage computes with exact relations only;
        their taint then comes from the inputs alone."""
        return ProducerInfo(self.name, self.version, self.fidelity, False)

    def estimated_compute_cost(self, candidate: Candidate) -> ComputeCost:
        return NEGLIGIBLE

    @abstractmethod
    def run(self, ctx: EvaluationContext) -> None:
        """Read inputs/upstream outputs from ``ctx`` and write outputs with ``ctx.put``."""

    def evaluate(
        self,
        candidate: Candidate,
        upstream: Mapping[str, Estimate] | None = None,
        *,
        n_samples: int = 256,
        seed: int = 0,
    ) -> EvaluationResult:
        ctx = EvaluationContext(candidate, n_samples, rng_for(candidate.physics_hash(), seed))
        for key, est in (upstream or {}).items():
            ctx.inject(key, est)
        return run_stage(self, ctx)


def run_stage(stage: MonteCarloEvaluator | Evaluator, ctx: EvaluationContext) -> EvaluationResult:
    before = set(ctx.outputs)
    before_diagnostics = set(ctx.diagnostics)
    n_flags = len(ctx.flags)
    start = time.perf_counter()
    stage.run(ctx)
    walltime = time.perf_counter() - start
    new_keys = [k for k in ctx.outputs if k not in before]
    return EvaluationResult(
        evaluator=stage.name,
        evaluator_version=stage.version,
        fidelity=stage.fidelity,
        is_toy=stage.is_toy,
        outputs=ctx.estimates(new_keys),
        flags=ctx.flags[n_flags:],
        diagnostics={k: v for k, v in ctx.diagnostics.items() if k not in before_diagnostics},
        estimated_compute_cost=stage.estimated_compute_cost(ctx.candidate),
        walltime_s=walltime,
    )
