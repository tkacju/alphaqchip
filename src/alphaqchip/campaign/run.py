"""Discovery campaign: screen -> select -> escalate by need -> report (docs/discovery.md).

* **screen** thousands of architectures with the fast pipeline: a search run
  (``campaign.screen.search``), or existing runs merged (``campaign.screen.runs``,
  e.g. the shards of a SLURM array);
* **select** the top designs, deduplicated by physics and capped per role assignment;
* **escalate**: each finalist is rebuilt exactly from its genome, evaluated and
  given a dossier; the workload planner turns its critical gaps into tasks; local
  tasks run here (circuit-level QEC, CCE bath limit, layout + verification), the
  rest are listed with the command and resource that runs them (HPC DFT, GPU
  layout training) or listed as data needs;
* **report**: finalists re-ranked with the escalated numbers, the workload plan and
  the data needs.
"""

from __future__ import annotations

import glob
import json
import math
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from alphaqchip import TOY_BANNER
from alphaqchip.architectures import build_candidate
from alphaqchip.architectures.base import Override
from alphaqchip.campaign.config import CampaignConfig
from alphaqchip.campaign.planner import Task, gaps, plan
from alphaqchip.config import AppConfig, ConfigError, load_architecture, load_config
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.redaction import redact_environment
from alphaqchip.data.store import RunStore, read_table
from alphaqchip.dossier import AspectResult, assess, score
from alphaqchip.workflows.evaluate_candidate import build_pipeline

Progress = Callable[[str], None]


@dataclass
class Finalist:
    label: str
    architecture: str
    overrides: dict[str, Override]
    temperature: Estimate | None
    row: dict[str, Any]
    run: str
    front: int = 0  # constrained Pareto front of the screen (0 = best)
    candidate: Any = None
    evaluation: Any = None
    dossier: list[AspectResult] = field(default_factory=list)
    metrics: dict[str, float] = field(default_factory=dict)
    notes: dict[str, str] = field(default_factory=dict)

    def build(self, profile: str, config_dir: str | None) -> Any:
        arch = load_architecture(self.architecture, profile, config_dir)
        return build_candidate(arch, overrides=self.overrides or None, temperature=self.temperature)


@dataclass
class CampaignOutcome:
    report: str
    summary: dict[str, Any]
    contains_toy: bool
    finalists: list[Finalist]
    tasks: list[Task]


def _campaign(cfg: AppConfig) -> CampaignConfig:
    if cfg.campaign is None:
        raise ConfigError("choose a campaign, e.g. campaign=room_temperature")
    return cfg.campaign


# ------------------------------------------------------------------ screen
def screen(cfg: AppConfig, profile: str, config_dir: str | None, progress: Progress) -> list[Path]:
    """Search run directories to select from: merged existing runs or a new screen."""
    cc = _campaign(cfg)
    if cc.screen.runs:
        runs = sorted(
            {
                Path(p)
                for pattern in cc.screen.runs
                for p in glob.glob(str(Path(pattern).expanduser()))
            }
        )
        runs = [r for r in runs if (r / "evaluations.parquet").is_file()]
        if not runs:
            raise ConfigError(f"no search runs with evaluations.parquet match {cc.screen.runs}")
        progress(f"screen: merging {len(runs)} existing search runs")
        return runs
    from alphaqchip.workflows.search import SearchRunner

    overrides = [f"search={cc.screen.search}", *cc.screen.overrides, f"seed={cfg.seed}"]
    search_cfg, raw = load_config(overrides, profile, config_dir)
    # the screen writes where the campaign does (paths given on the command line included)
    search_cfg = search_cfg.model_copy(update={"paths": cfg.paths})
    raw["paths"] = cfg.paths.model_dump(mode="json")
    store = RunStore(search_cfg.paths.results, "search", name=f"campaign-{cc.name}")
    store.write_yaml("config.yaml", raw)
    progress(f"screen: search {cc.screen.search} -> {store.path}")
    runner = SearchRunner(search_cfg, profile=profile, config_dir=config_dir, store=store)
    runner.write(runner.run(), plot=False)
    return [store.path]


# ------------------------------------------------------------------ select
def _platforms(row: dict[str, Any]) -> set[str]:
    """Platforms a design's roles use (``var.roles.memory = fullerene_lit.nuclear``)."""
    return {
        str(v).split(".")[0] for k, v in row.items() if k.startswith("var.roles.") and v is not None
    }


def constrained_fronts(rows: list[dict[str, Any]], objectives: list[Any]) -> np.ndarray:
    """Front index of each row: feasible designs by their objectives first, then the
    infeasible ones with their total violation as one more objective (so a design far
    from feasibility but cheap still competes with one close to it but expensive)."""
    from alphaqchip.optimization.pareto import non_dominated_sort

    F = (
        np.column_stack(
            [
                o.transform(np.array([r.get(f"objective.{o.name}", np.nan) for r in rows], float))
                for o in objectives
            ]
        )
        if objectives
        else np.zeros((len(rows), 0))
    )
    violation = np.array([float(r.get("total_violation") or 0.0) for r in rows])
    fronts = np.zeros(len(rows), dtype=int)
    next_front = 0
    for mask, G in ((violation <= 0, F), (violation > 0, np.column_stack([F, violation]))):
        idx = np.nonzero(mask)[0]
        if idx.size:
            for front in non_dominated_sort(G[idx]):
                fronts[idx[front]] = next_front
                next_front += 1
    return fronts


def select(
    runs: list[Path], cc: CampaignConfig, profile: str, config_dir: str | None
) -> tuple[list[Finalist], dict[str, int]]:
    from alphaqchip.optimization.search_space import Genome
    from alphaqchip.workflows.search import SearchRunner

    sel = cc.select
    columns = [  # what selection needs (a merged screen has ~10^5 rows x ~450 columns)
        "candidate_id",
        "candidate_name",
        "physics_hash",
        "architecture_option",
        "feasible",
        "total_violation",
        "in_final_set",
        sel.rank_by,
        "objective.",
        "var.",
    ]
    rows: list[tuple[Path, dict[str, Any]]] = []
    for run in runs:
        rows += [(run, r) for r in read_table(run / "evaluations.parquet", columns)]
    stats = {
        "evaluated": len(rows),
        "unique": len({r["physics_hash"] for _, r in rows}),
        "feasible": len({r["physics_hash"] for _, r in rows if r.get("feasible")}),
    }
    if sel.platforms:
        allowed = set(sel.platforms)
        rows = [(run, r) for run, r in rows if _platforms(r) <= allowed]

    def order(r: dict[str, Any]) -> float:
        v = r.get(sel.rank_by)
        if v is None or not math.isfinite(v):
            return math.inf
        return float(v) if sel.ascending else -float(v)

    best: dict[str, tuple[Path, dict[str, Any]]] = {}  # one row per physics
    for run, r in rows:
        h = r["physics_hash"]
        if r.get("architecture_option") and (h not in best or order(r) < order(best[h][1])):
            best[h] = (run, r)
    pool = sorted(best.values(), key=lambda it: (not it[1].get("in_final_set"), order(it[1])))
    pool = pool[: sel.pool]
    stats["candidates"] = len(best)

    runners: dict[Path, Any] = {}

    def runner_for(run: Path) -> Any:
        if run not in runners:
            search_cfg = AppConfig.model_validate(yaml.safe_load((run / "config.yaml").read_text()))
            runners[run] = SearchRunner(search_cfg, profile=profile, config_dir=config_dir)
        return runners[run]

    fronts = np.zeros(len(pool), dtype=int)
    if sel.mode == "pareto" and pool:
        fronts = constrained_fronts([r for _, r in pool], runner_for(pool[0][0]).objectives)
    finalists: list[Finalist] = []
    per_class: dict[str, int] = {}
    for i in sorted(range(len(pool)), key=lambda i: (fronts[i], order(pool[i][1]))):
        run, r = pool[i]
        name = str(r.get("candidate_name", ""))
        if per_class.get(name, 0) >= sel.per_class:
            continue
        runner = runner_for(run)
        families = [f.architecture for f in runner.space.families]
        if r["architecture_option"] not in families:
            continue
        family = families.index(r["architecture_option"])
        names = {v.path for v in runner.space.families[family].variables}
        values = {k[4:]: v for k, v in r.items() if k.startswith("var.") and k[4:] in names}
        genome = Genome(family=family, values=values)
        per_class[name] = per_class.get(name, 0) + 1
        finalists.append(
            Finalist(
                label=f"#{len(finalists) + 1} {name}",
                architecture=r["architecture_option"],
                overrides=runner.space.overrides(genome),
                temperature=runner.temperature,
                row=r,
                run=str(run),
                front=int(fronts[i]),
            )
        )
        if len(finalists) >= sel.top_k:
            break
    return finalists, stats


# ------------------------------------------------------------------ local resolvers
def _median(ev: Any, key: str) -> float:
    est = ev.outputs.get(key)
    return float("nan") if est is None else float(est.statistic("median"))


class LocalResolvers:
    """Resolvers that run in this process (``run here`` tasks)."""

    def __init__(self, cfg: AppConfig, profile: str, config_dir: str | None) -> None:
        self.cfg = cfg
        self.profile = profile
        self.config_dir = config_dir
        self._circuit: Any = None

    def run(self, name: str, f: Finalist) -> str:
        method = getattr(self, name, None)
        if method is None:
            return "no local runner"
        try:
            return str(method(f))
        except Exception as exc:  # one failing design must not stop the campaign
            return redact_environment(f"failed: {type(exc).__name__}: {exc}")[:200]

    def circuit_qec(self, f: Finalist) -> str:
        if self._circuit is None:
            circuit_cfg, _ = load_config(["physics=circuit"], self.profile, self.config_dir)
            self._circuit = build_pipeline(
                circuit_cfg.physics, circuit_cfg.cost, circuit_cfg.scaling
            )
        n = _campaign(self.cfg).escalate.n_samples
        ev = self._circuit.evaluate(f.candidate, n_samples=n, seed=self.cfg.seed)
        scale = _median(ev, "qec.circuit.threshold_scale")
        f.metrics["circuit_threshold_scale"] = scale
        f.metrics["circuit_p_eff_over_threshold"] = _median(ev, "qec.p_eff_over_threshold")
        if not math.isfinite(scale):
            return "no circuit-level result (Stim missing or no surface code)"
        verdict = (
            f"below threshold by {scale:.2g}x"
            if scale >= 1
            else f"errors must shrink {1 / scale:.3g}x"
        )
        return f"threshold scale {scale:.3g} ({verdict})"

    def cce_bath(self, f: Finalist) -> str:
        from alphaqchip.spin.cce import bath_t2
        from alphaqchip.spin.cce_presets import PRESETS, preset_for

        found = preset_for(f.candidate)
        if found is None:
            return "no CCE preset for this host (needs a structure and a central spin)"
        name, c13 = found
        result = bath_t2(PRESETS[name](c13=max(c13, 1e-5)))
        t2_bath = result.t2_ms() * 1e-3
        if not math.isfinite(t2_bath):
            t2_bath = float(np.nanmean(result.t2_per_seed_ms())) * 1e-3
        cell = f.candidate.cell
        proc = cell.ancilla_component or cell.data_component
        t2 = _median(f.evaluation, f"comp.{proc}.T2_eff")
        f.metrics["bath_T2_s"] = t2_bath
        share = t2 / t2_bath if t2_bath > 0 else float("nan")
        return (
            f"{name}: 13C-bath limit {t2_bath * 1e3:.3g} ms vs design T2 {t2 * 1e3:.3g} ms "
            f"(bath share of the decoherence ~{share:.0%})"
        )

    def layout(self, f: Finalist) -> str:
        from alphaqchip.layout.baselines import lattice_search
        from alphaqchip.layout.netlist import netlist_from_evaluation
        from alphaqchip.layout.proxy import LayoutProxy
        from alphaqchip.layout.verify import apply_layout, layout_effect

        try:
            netlist = netlist_from_evaluation(f.candidate, f.evaluation, crosstalk_suppression=1e-3)
        except ValueError as exc:
            return f"not laid out: {exc}"
        proxy = LayoutProxy(netlist, "cpu")
        _, lattice, _ = lattice_search(proxy, 512, 2, np.random.default_rng(self.cfg.seed))
        pipeline = build_pipeline(self.cfg.physics, self.cfg.cost, self.cfg.scaling)
        n = _campaign(self.cfg).escalate.n_samples
        pitch = netlist.physics.reference_pitch_m

        def verified(positions: np.ndarray, label: str) -> tuple[float, Any]:
            # both layouts get their geometric crosstalk, so they compare like for like
            effect = layout_effect(netlist, positions * pitch)
            ev = pipeline.evaluate(
                apply_layout(f.candidate, effect, label),
                n_samples=n,
                seed=self.cfg.seed,
                common_random_numbers=f.evaluation.physics_hash,
            )
            return _median(ev, "qec.p_eff_over_threshold"), effect

        regular, _ = verified(netlist.regular_positions(1.0), "regular")
        best, effect = verified(lattice, "lattice")
        f.metrics["layout_regular_p_eff_over_threshold"] = regular
        f.metrics["layout_p_eff_over_threshold"] = best
        return (
            f"p_eff/threshold with layout crosstalk: regular lattice {regular:.3g} -> best lattice "
            f"{best:.3g} (coupling x{effect.coupling_factor:.2g}, area x{effect.area_ratio:.2g})"
        )


def _dft_note(f: Finalist, results: Path) -> str:
    """Result of the hyperfine DFT for this design's spin centre, or the job that computes it."""
    from alphaqchip.quantum_chemistry.hyperfine import A_14N_C60_MHZ, calibrated_mhz
    from alphaqchip.spin.cce_presets import preset_for

    found = preset_for(f.candidate)
    if found is None or found[0] != "n_c60":
        return "needs a structure and a DFT recipe for this spin centre"
    notes = []
    for path in sorted((results / "dft").glob("n_c60_*.json")):
        mol = json.loads(path.read_text())
        atom_path = path.with_name(path.name.replace("n_c60_", "n_atom_"))
        if not mol.get("converged") or not atom_path.is_file():
            continue
        atom = json.loads(atom_path.read_text())
        a = calibrated_mhz(mol["a_iso_mhz"], atom["a_iso_mhz"])
        deviation = a / A_14N_C60_MHZ - 1.0
        verdict = "validated" if abs(deviation) <= 0.1 else "not validated: keep the measured value"
        notes.append(
            f"{mol['method']}: 14N A_iso {mol['a_iso_mhz']:.3g} MHz raw, {a:.3g} MHz calibrated "
            f"on the free atom, {deviation:+.0%} vs measured {A_14N_C60_MHZ} MHz ({verdict})"
        )
    if notes:
        return "; ".join(notes)
    return (
        "job: python scripts/dft_hyperfine.py n_atom --xc bhandhlyp && "
        "python scripts/dft_hyperfine.py n_c60 --xc bhandhlyp (~1 h, one core)"
    )


# ------------------------------------------------------------------ campaign
def run_campaign(
    cfg: AppConfig,
    *,
    profile: str = "local",
    config_dir: str | None = None,
    execute: bool = True,
    progress: Progress = lambda _m: None,
) -> CampaignOutcome:
    cc = _campaign(cfg)
    runs = screen(cfg, profile, config_dir, progress)
    finalists, stats = select(runs, cc, profile, config_dir)
    if not finalists:
        raise ConfigError("no finalists: the screen produced no ranked designs")
    pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
    for f in finalists:
        progress(f"dossier: {f.label}")
        f.candidate = f.build(profile, config_dir)
        f.evaluation = pipeline.evaluate(
            f.candidate, n_samples=cc.escalate.n_samples, seed=cfg.seed
        )
        f.dossier = assess(f.candidate, f.evaluation)
        f.metrics["p_eff_over_threshold"] = _median(f.evaluation, "qec.p_eff_over_threshold")
        f.metrics["score"] = score(f.dossier).fraction
    tasks = plan([(f.label, f.dossier) for f in finalists], cc)
    local = LocalResolvers(cfg, profile, config_dir)
    by_label = {f.label: f for f in finalists}
    for task in tasks:
        if task.resolver.name == "dft_hyperfine":
            for label in task.designs:
                task.outcome[label] = _dft_note(by_label[label], Path(cfg.paths.results))
        if not execute or not task.status.startswith("run here"):
            continue
        for label in task.designs:
            progress(f"{task.resolver.name}: {label}")
            task.outcome[label] = local.run(task.resolver.name, by_label[label])
    report = render(cc, runs, stats, finalists, tasks, execute)
    toy = any(f.evaluation.contains_toy for f in finalists)
    summary = {
        "campaign": cc.model_dump(mode="json"),
        "executed": execute,
        "contains_toy": toy,
        "runs": [str(r) for r in runs],
        "screen": stats,
        "finalists": [
            {
                "label": f.label,
                "candidate_name": f.row.get("candidate_name"),
                "architecture": f.architecture,
                "front": f.front,
                "run": f.run,
                "candidate_id": f.row.get("candidate_id"),
                "metrics": f.metrics,
                "score": asdict(score(f.dossier)),
                "dossier": f"dossiers/{i:02d}.json",
            }
            for i, f in enumerate(finalists, start=1)
        ],
        "tasks": [
            {
                "resolver": t.resolver.name,
                "title": t.resolver.title,
                "representation": t.resolver.representation.value,
                "resource": t.resolver.resource.value,
                "status": t.status,
                "cost": t.resolver.cost,
                "command": t.resolver.command,
                "experiment": t.resolver.experiment,
                "designs": t.designs,
                "aspects": sorted(t.aspects),
                "outcome": t.outcome,
            }
            for t in tasks
        ],
        "data_needs": data_needs(finalists, tasks),
    }
    return CampaignOutcome(report, summary, toy, finalists, tasks)


def data_needs(finalists: list[Finalist], tasks: list[Task]) -> list[dict[str, Any]]:
    """Gaps only a measurement or a literature value can close, most common first."""
    needs = {a for t in tasks if t.resolver.name == "measurement" for a in t.aspects}
    counts: dict[str, dict[str, Any]] = {}
    for f in finalists:
        for g in gaps(f.dossier):
            if g.aspect.id in needs:
                entry = counts.setdefault(
                    g.aspect.id, {"aspect": g.aspect.id, "title": g.aspect.title, "designs": 0}
                )
                entry["designs"] += 1
    return sorted(counts.values(), key=lambda e: (-e["designs"], e["title"]))


def _fmt(x: float | None, digits: int = 3) -> str:
    return "-" if x is None or not math.isfinite(x) else f"{x:.{digits}g}"


def render(
    cc: CampaignConfig,
    runs: list[Path],
    stats: dict[str, int],
    finalists: list[Finalist],
    tasks: list[Task],
    executed: bool,
) -> str:
    toy = any(f.evaluation.contains_toy for f in finalists)
    lines = [f"# Discovery campaign: {cc.name}", ""]
    if toy:
        lines += [f"**{TOY_BANNER}** (finalists rest on toy inputs; see the dossier scores)", ""]
    sel = cc.select
    how = (
        "constrained Pareto fronts over the search objectives (infeasible designs with their "
        f"total violation as one more objective), ordered within a front by `{sel.rank_by}`"
        if sel.mode == "pareto"
        else f"ranked by `{sel.rank_by}`"
    )
    only = f", platforms limited to {', '.join(sel.platforms)}" if sel.platforms else ""
    lines += [
        "## Screen",
        "",
        f"- {stats['evaluated']} evaluations in {len(runs)} search run(s), "
        f"{stats['unique']} unique designs, {stats['feasible']} feasible "
        "(every hard constraint met at the median)",
        f"- finalists: {len(finalists)} (at most {sel.top_k}) from {stats['candidates']} "
        f"candidates{only}; {how}; "
        f"at most {sel.per_class} per role assignment",
        "",
        "## Finalists",
        "",
        "| design | front | p_eff / threshold (toy law) | circuit threshold scale | "
        "with best lattice | 13C-bath T2 | dossier score |",
        "|---|---|---|---|---|---|---|",
    ]
    order = sorted(
        finalists,
        key=lambda f: (
            -f.metrics.get("circuit_threshold_scale", float("-inf"))
            if math.isfinite(f.metrics.get("circuit_threshold_scale", float("nan")))
            else f.metrics.get("p_eff_over_threshold", float("inf"))
        ),
    )
    for f in order:
        m = f.metrics
        bath = m.get("bath_T2_s")
        bath_text = "-" if bath is None else _fmt(bath * 1e3) + " ms"
        dossier = _fmt(100 * m.get("score", float("nan")), 2)
        label = f.label.replace("|", "\\|")  # role separators would split the cell
        lines.append(
            f"| {label} | {f.front} | {_fmt(m.get('p_eff_over_threshold'))} | "
            f"{_fmt(m.get('circuit_threshold_scale'))} | "
            f"{_fmt(m.get('layout_p_eff_over_threshold'))} | {bath_text} | {dossier} % |"
        )
    lines += [
        "",
        "Circuit threshold scale > 1: below threshold by that factor; < 1: every error rate "
        "must shrink by its inverse. The dossier score is the share of critical aspects that "
        "are sourced, computed or a design choice.",
        "",
        "## Workload plan",
        "",
        "| task | representation | resource | status | designs | aspects | cost | how |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for t in tasks:
        r = t.resolver
        lines.append(
            f"| {r.title} | {r.representation.value} | {r.resource.value} | {t.status} | "
            f"{len(t.designs)} | {', '.join(sorted(t.aspects))} | {r.cost} | {r.command or '-'} |"
        )
    outcomes = [t for t in tasks if t.outcome]
    if outcomes:
        lines += ["", "## Results of the resolvers", ""]
        for t in outcomes:
            lines.append(f"**{t.resolver.title}**")
            lines += [f"- {label}: {text}" for label, text in t.outcome.items()]
            lines.append("")
    needs = data_needs(finalists, tasks)
    if needs:
        lines += ["## Data needs (measurement or literature)", ""]
        for need in needs:
            lines.append(f"- {need['title']}: {need['designs']} of {len(finalists)} finalists")
    if not executed:
        lines += ["", "(plan only: no resolver was run)"]
    return "\n".join(lines) + "\n"
