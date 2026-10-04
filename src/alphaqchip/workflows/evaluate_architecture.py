"""Evaluate the architecture selected in the configuration (``alphaqchip evaluate``)."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

from alphaqchip.architectures import build_candidate
from alphaqchip.config import AppConfig
from alphaqchip.core.models import Candidate
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.workflows.evaluate_candidate import build_pipeline, evaluate_candidate


@dataclass
class ArchitectureEvaluation:
    candidate: Candidate
    evaluation: CandidateEvaluation
    distance_scan: list[tuple[int, CandidateEvaluation]] = field(default_factory=list)


def evaluate_architecture(
    cfg: AppConfig, *, scan_distances: Sequence[int] = ()
) -> ArchitectureEvaluation:
    temperature = cfg.scenario_temperature()
    pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
    candidate = build_candidate(cfg.architecture, temperature=temperature)

    def run(c: Candidate) -> CandidateEvaluation:
        return evaluate_candidate(
            c,
            pipeline,
            n_samples=cfg.sampling.n_samples,
            seed=cfg.seed,
            objectives=cfg.search.objectives,
            constraints=cfg.search.constraints,
            unknown_gsd=cfg.sampling.unknown_uncertainty_gsd,
            feasibility_probability=cfg.search.feasibility_probability,
            constraint_sets=cfg.search.constraint_sets(),
        )

    evaluation = run(candidate)
    scan = [
        (
            d,
            run(
                build_candidate(
                    cfg.architecture, overrides={"qec.distance": d}, temperature=temperature
                )
            ),
        )
        for d in scan_distances
    ]
    return ArchitectureEvaluation(candidate, evaluation, scan)
