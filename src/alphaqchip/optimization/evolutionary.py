"""NSGA-II-style constrained multi-objective evolutionary search.

Robust baseline for mixed categorical / integer / continuous genomes (where
Bayesian optimisation struggles). Constraint handling follows Deb's rules via
:func:`~alphaqchip.optimization.pareto.constrained_ranks`.

Determinism: given the RNG state and the evaluation function (which uses
common random numbers per candidate), a run is reproducible; checkpoints store
the RNG state, population and evaluated points so a resumed run continues
exactly where it stopped.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.optimization.pareto import constrained_ranks, crowding_distance
from alphaqchip.optimization.search_space import Genome, SearchSpace

FloatArray = npt.NDArray[np.float64]


@dataclass
class EvaluatedPoint:
    genome: Genome
    candidate_id: str
    F: FloatArray
    violation: float
    feasible: bool
    generation: int
    evaluation: Any = None  # CandidateEvaluation, kept in memory only
    reason: str | None = None  # why the genome could not be built (invalid genomes)
    row: dict[str, Any] | None = None  # Parquet row once the evaluation is compacted (memory)

    def to_record(self) -> dict[str, Any]:
        record = {
            "genome": self.genome.model_dump(mode="json"),
            "candidate_id": self.candidate_id,
            "F": [float(x) if np.isfinite(x) else None for x in self.F],
            "violation": self.violation,
            "feasible": self.feasible,
            "generation": self.generation,
        }
        if self.reason is not None:
            record["reason"] = self.reason
        return record

    @classmethod
    def from_record(cls, record: dict[str, Any]) -> EvaluatedPoint:
        return cls(
            genome=Genome.model_validate(record["genome"]),
            candidate_id=record["candidate_id"],
            F=np.array([np.inf if x is None else x for x in record["F"]], dtype=float),
            violation=float(record["violation"]),
            feasible=bool(record["feasible"]),
            generation=int(record["generation"]),
            reason=record.get("reason"),
        )


EvaluateFn = Callable[[Sequence[Genome], int], list[EvaluatedPoint]]
GenerationCallback = Callable[
    [int, list[EvaluatedPoint], list[EvaluatedPoint], np.random.Generator], None
]


class NSGA2:
    def __init__(
        self,
        space: SearchSpace,
        evaluate: EvaluateFn,
        *,
        population_size: int,
        rng: np.random.Generator,
        crossover_rate: float = 0.9,
        mutation_rate: float = 0.3,
        on_generation: GenerationCallback | None = None,
        is_valid: Callable[[Genome], bool] | None = None,
        proposal_tries: int = 1,
    ) -> None:
        if population_size < 4:
            raise ValueError("population_size must be >= 4")
        self.space = space
        self._evaluate = evaluate
        self.population_size = population_size
        self.rng = rng
        self.crossover_rate = crossover_rate
        self.mutation_rate = mutation_rate
        self.on_generation = on_generation
        self.is_valid = is_valid  # e.g. "the candidate can be built"; None: no check
        self.proposal_tries = max(1, proposal_tries)
        self.archive: list[EvaluatedPoint] = []
        self._cache: dict[str, EvaluatedPoint] = {}

    # ------------------------------------------------------------ evaluation
    def evaluate(self, genomes: Sequence[Genome], generation: int) -> list[EvaluatedPoint]:
        todo = [g for g in genomes if g.key not in self._cache]
        unique = list({g.key: g for g in todo}.values())
        if unique:
            for point in self._evaluate(unique, generation):
                self._cache[point.genome.key] = point
                self.archive.append(point)
        return [self._cache[g.key] for g in genomes]

    def restore(self, archive: Sequence[EvaluatedPoint]) -> None:
        self.archive = list(archive)
        self._cache = {p.genome.key: p for p in archive}

    # ------------------------------------------------------------ operators
    @staticmethod
    def _rank_and_crowd(
        points: Sequence[EvaluatedPoint],
    ) -> tuple[npt.NDArray[np.int64], FloatArray]:
        F = np.array([p.F for p in points])
        violation = np.array([p.violation for p in points])
        ranks = constrained_ranks(F, violation)
        crowd = np.zeros(len(points))
        for r in np.unique(ranks):
            idx = np.nonzero(ranks == r)[0]
            finite = np.where(np.isfinite(F[idx]), F[idx], 1e300)
            crowd[idx] = crowding_distance(finite)
        return ranks, crowd

    def _tournament(
        self, points: Sequence[EvaluatedPoint], ranks: npt.NDArray[np.int64], crowd: FloatArray
    ) -> Genome:
        i, j = self.rng.integers(len(points), size=2)
        if ranks[i] != ranks[j]:
            return points[i if ranks[i] < ranks[j] else j].genome
        return points[i if crowd[i] >= crowd[j] else j].genome

    def _propose(self, make: Callable[[], Genome]) -> Genome:
        """A genome from ``make``, redrawn while ``is_valid`` rejects it (bounded tries; the
        last draw is returned unchecked and evaluated as invalid if it cannot be built)."""
        genome = make()
        for _ in range(self.proposal_tries - 1):
            if self.is_valid is None or self.is_valid(genome):
                break
            genome = make()
        return genome

    def make_offspring(self, population: Sequence[EvaluatedPoint]) -> list[Genome]:
        ranks, crowd = self._rank_and_crowd(population)
        parents: list[Genome] = []

        def child() -> Genome:  # same draw order as plain NSGA-II when nothing is rejected
            if not parents:
                a, b = (
                    self._tournament(population, ranks, crowd),
                    self._tournament(population, ranks, crowd),
                )
                if self.rng.uniform() < self.crossover_rate:
                    a, b = self.space.crossover(a, b, self.rng)
                parents.extend((a, b))
            return self.space.mutate(parents.pop(0), self.rng, self.mutation_rate)

        return [self._propose(child) for _ in range(self.population_size)]

    def survive(self, merged: Sequence[EvaluatedPoint]) -> list[EvaluatedPoint]:
        unique = list({p.genome.key: p for p in merged}.values())
        ranks, crowd = self._rank_and_crowd(unique)
        order = sorted(
            range(len(unique)), key=lambda k: (ranks[k], -crowd[k], unique[k].genome.key)
        )
        return [unique[k] for k in order[: self.population_size]]

    # ------------------------------------------------------------ driver
    def initialize(self) -> list[EvaluatedPoint]:
        genomes = self.space.seed_genomes(self.rng)
        if len(genomes) > self.population_size:
            raise ValueError(
                f"{len(genomes)} seed genomes exceed the population size {self.population_size}"
            )
        genomes += [
            self._propose(lambda: self.space.sample(self.rng))
            for _ in range(self.population_size - len(genomes))
        ]
        return self.evaluate(genomes, generation=0)

    def run(
        self,
        generations: int,
        population: list[EvaluatedPoint] | None = None,
        start_generation: int = 0,
    ) -> list[EvaluatedPoint]:
        if population is None:
            population = self.initialize()
            if self.on_generation is not None:
                self.on_generation(0, population, self.archive, self.rng)
            start_generation = 0
        for generation in range(start_generation + 1, generations + 1):
            offspring = self.evaluate(self.make_offspring(population), generation)
            population = self.survive([*population, *offspring])
            if self.on_generation is not None:
                self.on_generation(generation, population, self.archive, self.rng)
        return population
