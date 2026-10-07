"""Search workflow: ``alphaqchip search search=<name>`` (and ``alphaqchip demo``).

Strategies
----------
``seed_grid``  evaluate listed architecture seeds over a list of code distances
               (the toy comparison / demonstration)
``nsga2``      constrained multi-objective evolutionary search, checkpointed
               after every generation and resumable (``run.resume=<run dir>``)
``mobo``       pool-based multi-objective Bayesian optimisation
``random``     random search (baseline)

Outputs per run directory: ``evaluations.parquet`` (every evaluated point),
``pareto.parquet`` (final set with ranks and Pareto probabilities),
``candidates.jsonl`` (full candidate graphs of the final set), ``report.txt``,
``tradeoff_*.png`` (if matplotlib is installed), ``checkpoint.json`` (nsga2)
and ``run_record.json`` (written by the CLI).
"""

from __future__ import annotations

import logging
import multiprocessing
import sys
from collections import Counter
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.architectures import ArchitectureConfig, build_candidate
from alphaqchip.architectures.base import PreparedParams, prepare_params
from alphaqchip.config import AppConfig, ConfigError, load_architecture
from alphaqchip.core.models import Candidate
from alphaqchip.data.checkpoint import (
    CHECKPOINT_NAME,
    load_checkpoint,
    rng_from_state,
    rng_state,
    save_checkpoint,
)
from alphaqchip.data.schemas import evaluation_row
from alphaqchip.data.store import RunStore
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.optimization.bayesian import PoolMOBO
from alphaqchip.optimization.evolutionary import NSGA2, EvaluatedPoint
from alphaqchip.optimization.objectives import Objective, objective_samples, primary
from alphaqchip.optimization.pareto import (
    constrained_ranks,
    pareto_mask,
    pareto_membership_probability,
)
from alphaqchip.optimization.search_space import (
    CategoricalVariable,
    FamilySpace,
    Genome,
    SearchSpace,
    Variable,
)
from alphaqchip.reporting import (
    architecture_class_section,
    comparison_report,
    invalid_genomes_section,
    plot_tradeoff,
    scaling_comparison_table,
    target_fronts_section,
)
from alphaqchip.workflows.evaluate_candidate import build_pipeline

log = logging.getLogger(__name__)

_WORKER: SearchRunner | None = None  # per worker process (search.workers > 1)


def _init_worker(cfg: AppConfig, profile: str, config_dir: str | Path | None) -> None:
    global _WORKER
    _WORKER = SearchRunner(cfg, profile=profile, config_dir=config_dir)


def _worker_evaluate(genome: Genome, generation: int) -> EvaluatedPoint:
    assert _WORKER is not None, "worker not initialised"
    return _WORKER.evaluate_genome(genome, generation)


def invalid_reason(exc: ValueError) -> str:
    """One-line reason from a build error (pydantic: the first 'Value error, ...' entry)."""
    for line in str(exc).splitlines():
        text = line.strip()
        if text.startswith("Value error, "):
            return text.removeprefix("Value error, ").split(" [type=")[0]
    lines = [line.strip() for line in str(exc).splitlines() if line.strip()]
    return lines[0] if lines else type(exc).__name__


FloatArray = npt.NDArray[np.float64]
INVALID_VIOLATION = 1e6


@dataclass
class SearchOutcome:
    points: list[EvaluatedPoint]
    final: list[EvaluatedPoint]
    objectives: list[Objective]
    ranks: npt.NDArray[np.int64]
    pareto_feasible: npt.NDArray[np.bool_]
    pareto_unconstrained: npt.NDArray[np.bool_]
    p_nondominated: FloatArray | None
    report: str = ""
    artifacts: dict[str, str] = field(default_factory=dict)

    @property
    def evaluations(self) -> list[CandidateEvaluation]:
        return [p.evaluation for p in self.final if p.evaluation is not None]

    @property
    def contains_toy(self) -> bool:
        return any(e.contains_toy for e in self.evaluations)


class SearchRunner:
    def __init__(
        self,
        cfg: AppConfig,
        *,
        profile: str = "local",
        config_dir: str | Path | None = None,
        store: RunStore | None = None,
    ) -> None:
        self.cfg = cfg
        self.search = cfg.search
        self.profile = profile
        self.config_dir = config_dir
        self.store = store
        self.all_objectives = list(self.search.objectives)
        self.objectives = primary(self.all_objectives)  # define the Pareto front
        # outputs the reports read from archived (compacted) evaluations
        report_objectives = list(self.all_objectives)
        for target in self.search.targets:
            report_objectives += self.search.target_objectives(target)
        self._report_keys = frozenset(
            {o.quantity for o in report_objectives} | {"qec.p_eff_over_threshold"}
        )
        self.pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
        self.n_samples = self.search.n_samples or cfg.sampling.n_samples
        self.temperature = cfg.scenario_temperature()
        self.space = self._make_space()
        self._architectures: dict[int, ArchitectureConfig] = {}
        self._built: dict[str, Candidate] = {}  # candidates built while checking proposals
        self._prepared: dict[int, PreparedParams] = {}  # validated params per family
        self._pool: ProcessPoolExecutor | None = None  # set while run() uses workers
        self.rejected: Counter[str] = Counter()  # proposals redrawn because unbuildable

    # ---------------------------------------------------------------- setup
    def _make_space(self) -> SearchSpace:
        s = self.search
        if s.strategy == "seed_grid":
            if not s.seeds:
                raise ConfigError("seed_grid search needs 'seeds'")
            variables: list[Variable] = (
                [CategoricalVariable(path="qec.distance", choices=list(s.distances))]
                if s.distances
                else []
            )
            return SearchSpace(
                families=[FamilySpace(architecture=a, variables=variables) for a in s.seeds]
            )
        if s.space is None:
            raise ConfigError(f"strategy {s.strategy!r} needs a 'space'")
        return s.space

    def architecture(self, family: int) -> ArchitectureConfig:
        if family not in self._architectures:
            option = self.space.families[family].architecture
            self._architectures[family] = load_architecture(option, self.profile, self.config_dir)
        return self._architectures[family]

    def candidate(self, genome: Genome) -> Candidate:
        config = self.architecture(genome.family)
        if genome.family not in self._prepared:
            self._prepared[genome.family] = prepare_params(config)
        return build_candidate(
            config,
            overrides=self.space.overrides(genome),
            temperature=self.temperature,
            parents=genome.parents,
            prepared=self._prepared[genome.family],
        )

    def is_valid(self, genome: Genome) -> bool:
        """Whether the genome's candidate can be built; rejections are counted by reason."""
        try:
            self._built[genome.key] = self.candidate(genome)
        except ValueError as exc:
            self.rejected[invalid_reason(exc)] += 1
            return False
        return True

    # ------------------------------------------------------------ evaluation
    def evaluate_genomes(self, genomes: Sequence[Genome], generation: int) -> list[EvaluatedPoint]:
        """Evaluate genomes in order; with ``search.workers > 1`` in parallel processes.
        Each candidate's random draws depend only on its physics, so the points are
        identical for any number of workers."""
        built, self._built = self._built, {}
        if self._pool is not None and len(genomes) > 1:
            return list(self._pool.map(_worker_evaluate, genomes, [generation] * len(genomes)))
        return [self.evaluate_genome(g, generation, built.get(g.key)) for g in genomes]

    def evaluate_genome(
        self, genome: Genome, generation: int, candidate: Candidate | None = None
    ) -> EvaluatedPoint:
        try:
            cand = candidate or self.candidate(genome)
        except ValueError as exc:
            reason = invalid_reason(exc)
            log.warning("invalid genome %s: %s", genome.values, reason)
            return EvaluatedPoint(
                genome,
                "invalid",
                np.full(len(self.objectives), np.inf),
                INVALID_VIOLATION,
                False,
                generation,
                reason=reason,
            )
        ev = self.pipeline.evaluate(
            cand,
            n_samples=self.n_samples,
            seed=self.cfg.seed,
            objectives=self.all_objectives,
            constraints=self.search.constraints,
            unknown_gsd=self.cfg.sampling.unknown_uncertainty_gsd,
            keep_samples=self.search.keep_samples,
            feasibility_probability=self.search.feasibility_probability,
            constraint_sets=self.search.constraint_sets(),
        )
        F = np.array([float(o.transform(o.value(ev))) for o in self.objectives])
        return EvaluatedPoint(genome, cand.id, F, ev.total_violation, ev.feasible, generation, ev)

    def _ensure_evaluations(self, points: list[EvaluatedPoint]) -> list[EvaluatedPoint]:
        """Re-evaluate restored or compacted points (checkpoints keep summaries only, the
        archive keeps rows); deterministic, so the results are those of the first run."""

        def incomplete(p: EvaluatedPoint) -> bool:
            return (p.evaluation is None or p.row is not None) and p.candidate_id != "invalid"

        missing = [p for p in points if incomplete(p)]
        if missing:
            fresh = {
                p.genome.key: p for p in self.evaluate_genomes([p.genome for p in missing], -1)
            }
            points = [fresh.get(p.genome.key, p) if incomplete(p) else p for p in points]
        return points

    def _compact(self, points: Sequence[EvaluatedPoint]) -> None:
        """Keep a point's Parquet row and the outputs the reports read; drop the rest.

        An evaluation holds ~400 estimates with provenance (~1 MB); thousands of archived
        designs would not fit in memory otherwise. Designs that come back into the final
        population are re-evaluated (deterministically) by ``_ensure_evaluations``.
        """
        for p in points:
            ev = p.evaluation
            if ev is None or p.row is not None:
                continue
            p.row = {sys.intern(k): v for k, v in evaluation_row(ev, self.all_objectives).items()}
            outputs = {k: v for k, v in ev.outputs.items() if k in self._report_keys}
            p.evaluation = ev.model_copy(update={"results": [], "outputs": outputs})

    # ------------------------------------------------------------ strategies
    def run(self) -> SearchOutcome:
        if self.search.workers <= 1:
            return self._run()
        context = multiprocessing.get_context("spawn")  # fork is unsafe with threaded libraries
        with ProcessPoolExecutor(
            max_workers=self.search.workers,
            mp_context=context,
            initializer=_init_worker,
            initargs=(self.cfg, self.profile, self.config_dir),
        ) as pool:
            self._pool = pool
            try:
                return self._run()
            finally:
                self._pool = None

    def _run(self) -> SearchOutcome:
        strategy = self.search.strategy
        rng = np.random.default_rng(self.cfg.seed)
        if strategy == "seed_grid":
            genomes = self._grid_genomes()
            points = self.evaluate_genomes(genomes, 0)
            return self.summarize(points, points)
        if strategy == "random":
            genomes = [self.space.sample(rng) for _ in range(self.search.budget)]
            unique = list({g.key: g for g in genomes}.values())
            points = self.evaluate_genomes(unique, 0)
            return self.summarize(points, points)
        if strategy == "mobo":
            mobo = PoolMOBO(
                self.space,
                self.evaluate_genomes,
                rng=rng,
                acquisition=self.search.acquisition,
                pool_size=self.search.pool_size,
                batch_size=self.search.batch_size,
                n_initial=self.search.n_initial,
                n_members=self.search.ensemble_members,
            )
            archive = mobo.run(self.search.iterations)
            return self.summarize(archive, archive)
        return self._run_nsga2(rng)

    def _grid_genomes(self) -> list[Genome]:
        genomes = []
        for index, fam in enumerate(self.space.families):
            if fam.variables:
                var = fam.variables[0]
                assert isinstance(var, CategoricalVariable)
                genomes += [Genome(family=index, values={var.path: c}) for c in var.choices]
            else:
                genomes.append(Genome(family=index, values={}))
        return genomes

    def _checkpoint_path(self) -> Path | None:
        return None if self.store is None else self.store.path / CHECKPOINT_NAME

    def _run_nsga2(self, rng: np.random.Generator) -> SearchOutcome:
        ckpt_path = self._checkpoint_path()

        def on_generation(
            gen: int,
            population: list[EvaluatedPoint],
            archive: list[EvaluatedPoint],
            state_rng: np.random.Generator,
        ) -> None:
            log.info(
                "generation %d: %d evaluated, %d feasible in population",
                gen,
                len(archive),
                sum(p.feasible for p in population),
            )
            alive = {id(p) for p in population}
            self._compact([p for p in archive if id(p) not in alive])
            if ckpt_path is not None:
                save_checkpoint(
                    ckpt_path,
                    {
                        "generation": gen,
                        "rng": rng_state(state_rng),
                        "population": [p.genome.key for p in population],
                        "archive": [p.to_record() for p in archive],
                        "search": self.search.name,
                    },
                )

        start, population = 0, None
        engine = NSGA2(
            self.space,
            self.evaluate_genomes,
            population_size=self.search.population_size,
            rng=rng,
            crossover_rate=self.search.crossover_rate,
            mutation_rate=self.search.mutation_rate,
            on_generation=on_generation,
            is_valid=self.is_valid if self.search.proposal_tries > 1 else None,
            proposal_tries=self.search.proposal_tries,
        )
        if self.cfg.run.resume:
            state = load_checkpoint(Path(self.cfg.run.resume) / CHECKPOINT_NAME)
            if state.get("search") != self.search.name:
                raise ConfigError(f"checkpoint belongs to search {state.get('search')!r}")
            archive = [EvaluatedPoint.from_record(r) for r in state["archive"]]
            engine.restore(archive)
            engine.rng = rng_from_state(state["rng"])
            by_key = {p.genome.key: p for p in archive}
            population = [by_key[k] for k in state["population"]]
            start = int(state["generation"])
            log.info("resuming from generation %d (%d archived points)", start, len(archive))
        population = engine.run(
            self.search.generations, population=population, start_generation=start
        )
        return self.summarize(engine.archive, population)

    # --------------------------------------------------------------- summary
    def summarize(self, points: list[EvaluatedPoint], final: list[EvaluatedPoint]) -> SearchOutcome:
        final = self._ensure_evaluations(list(final))
        F = np.array([p.F for p in final]) if final else np.zeros((0, len(self.objectives)))
        violation = np.array([p.violation for p in final])
        ranks = constrained_ranks(F, violation) if final else np.zeros(0, dtype=np.int64)
        feasible = np.array([p.feasible for p in final], dtype=bool)
        pareto_feasible = (ranks == 0) & feasible
        pareto_all = pareto_mask(F) if final else np.zeros(0, dtype=bool)
        evaluations = [p.evaluation for p in final]
        p_nd = None
        if all(e is not None for e in evaluations) and final:
            samples = objective_samples([e for e in evaluations if e is not None], self.objectives)
            if samples is not None:
                p_nd = pareto_membership_probability(samples, feasible)
        return SearchOutcome(
            points, final, self.objectives, ranks, pareto_feasible, pareto_all, p_nd
        )

    # ------------------------------------------------------------- artifacts
    def one_class_requirement_variables(self, outcome: SearchOutcome) -> list[str]:
        """Requirement-exploration variables of families whose designs all fall into one
        class (homogeneous or heterogeneous): free knobs the other class does not have."""
        classes: dict[int, set[bool]] = {}
        for p in outcome.points:
            if p.evaluation is not None:
                classes.setdefault(p.genome.family, set()).add(p.evaluation.heterogeneous)
        notes = []
        for index, fam in enumerate(self.space.families):
            paths = [
                v.path for v in fam.variables if v.description.startswith("requirement exploration")
            ]
            seen = classes.get(index, set())
            if paths and len(seen) == 1:
                kind = "heterogeneous" if True in seen else "homogeneous"
                notes.append(f"{fam.architecture} ({kind} only): {', '.join(paths)}")
        return notes

    def front_variables_section(self, outcome: SearchOutcome) -> str:
        """Ranges of search variables on the feasible front (shows requirement targets)."""
        front = [p for i, p in enumerate(outcome.final) if outcome.pareto_feasible[i]]
        if not front or self.search.strategy == "seed_grid":
            return ""
        lines = [
            "",
            "Search variables on the feasible Pareto front (min - max). Variables described as",
            "'requirement exploration' are TARGET values a design would need, "
            "not achieved properties:",
        ]
        for fam_index in sorted({p.genome.family for p in front}):
            fam = self.space.families[fam_index]
            members = [p for p in front if p.genome.family == fam_index]
            lines.append(f"  family {fam.architecture} ({len(members)} points):")
            for var in fam.variables:
                values = [p.genome.values[var.path] for p in members]
                if all(isinstance(v, int | float) and not isinstance(v, bool) for v in values):
                    unit = f" {getattr(var, 'unit', None) or ''}".rstrip()
                    span = f"{min(values):.3g} - {max(values):.3g}{unit}"
                else:
                    span = ", ".join(sorted({str(v) for v in values}))
                note = f"  [{var.description}]" if var.description else ""
                lines.append(f"    {var.path}: {span}{note}")
        return "\n".join(lines)

    def write(self, outcome: SearchOutcome, *, plot: bool = True) -> SearchOutcome:
        evaluations = outcome.evaluations
        title = (
            f"Search '{self.search.name}' ({self.search.strategy}), {len(outcome.final)} candidates"
        )
        outcome.report = (
            comparison_report(
                evaluations,
                self.objectives,
                ranks=[int(r) for r in outcome.ranks],
                pareto_feasible=[bool(x) for x in outcome.pareto_feasible],
                pareto_unconstrained=[bool(x) for x in outcome.pareto_unconstrained],
                p_nondominated=None
                if outcome.p_nondominated is None
                else [float(x) for x in outcome.p_nondominated],
                title=title,
            )
            if len(evaluations) == len(outcome.final)
            else title
        )
        outcome.report += self.front_variables_section(outcome)
        complete = [e for e in evaluations if e is not None]
        if complete and self.search.targets:
            outcome.report += (
                f"\n\nScalability at the reference scale (target: {self.search.target.value}):\n"
                + scaling_comparison_table(complete)
            )
            outcome.report += target_fronts_section(
                complete,
                {t.value: self.search.target_objectives(t) for t in self.search.targets},
                self.search.feasibility_probability,
            )
            evaluated = [p.evaluation for p in outcome.points if p.evaluation is not None]
            outcome.report += architecture_class_section(
                evaluated,
                {t.value: self.search.target_objectives(t) for t in self.search.targets},
                self.search.feasibility_probability,
                caveats=self.one_class_requirement_variables(outcome),
            )
        outcome.report += invalid_genomes_section(outcome.points, resampled=self.rejected)
        if self.store is None:
            return outcome
        store = self.store
        final_keys = {p.genome.key: i for i, p in enumerate(outcome.final)}
        rows = []
        for p in outcome.points:
            if p.evaluation is None and p.row is None:
                continue
            extra: dict[str, Any] = {
                "generation": p.generation,
                "genome_key": p.genome.key,
                "architecture_option": self.space.families[p.genome.family].architecture,
                **{f"var.{k}": v for k, v in p.genome.values.items()},
            }
            i = final_keys.get(p.genome.key)
            extra["in_final_set"] = i is not None
            if p.row is not None:
                rows.append({**p.row, **extra})
            else:
                rows.append(evaluation_row(p.evaluation, self.all_objectives, extra))
        outcome.artifacts["evaluations"] = str(store.write_table("evaluations.parquet", rows))
        pareto_rows = []
        for i, p in enumerate(outcome.final):
            if p.evaluation is None:
                continue
            pareto_rows.append(
                evaluation_row(
                    p.evaluation,
                    self.all_objectives,
                    {
                        "rank": int(outcome.ranks[i]),
                        "pareto_feasible": bool(outcome.pareto_feasible[i]),
                        "pareto_unconstrained": bool(outcome.pareto_unconstrained[i]),
                        "p_nondominated": None
                        if outcome.p_nondominated is None
                        else float(outcome.p_nondominated[i]),
                        "architecture_option": self.space.families[p.genome.family].architecture,
                        **{f"var.{k}": v for k, v in p.genome.values.items()},
                    },
                )
            )
        outcome.artifacts["pareto"] = str(store.write_table("pareto.parquet", pareto_rows))
        candidates = [
            self.candidate(p.genome) for p in outcome.final if p.candidate_id != "invalid"
        ]
        outcome.artifacts["candidates"] = str(store.write_jsonl("candidates.jsonl", candidates))
        outcome.artifacts["report"] = str(store.write_text("report.txt", outcome.report + "\n"))
        if plot and len(self.objectives) >= 2 and evaluations:
            pairs = [(self.objectives[0], self.objectives[1])]
            if len(self.objectives) >= 3:
                pairs.append((self.objectives[1], self.objectives[2]))
            for x, y in pairs:
                path = plot_tradeoff(
                    evaluations,
                    x,
                    y,
                    store.path / f"tradeoff_{x.name}_vs_{y.name}.png",
                    pareto_feasible=[bool(v) for v in outcome.pareto_feasible],
                    title=f"{self.search.name}: {y.name} vs {x.name}",
                )
                if path is not None:
                    store.register_file(path, "png")
                    outcome.artifacts[path.stem] = str(path)
        return outcome
