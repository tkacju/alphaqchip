"""Layout-agent workflows behind ``alphaqchip layout <action>`` (docs/layout_agent.md).

Actions:

* ``baselines``: build the netlists of ``layout.designs`` and lay them out with the
  baselines (regular lattice, best affine lattice, greedy, annealing, random);
* ``pretrain``: supervised reward-prediction pre-training of the encoder;
* ``train``: PPO on the training netlists (resumable), then evaluation on the test
  netlists (zero-shot, optional fine-tuning and annealing polish) against the
  baselines, and verification of the best layouts by the full pipeline;
* ``evaluate``: the same evaluation for a trained policy (``layout.policy``);
* ``verify``: one layout file (``layout.layout_file``) through the full pipeline.

With ``layout.search_run=<search run directory>`` the designs nearest to
threshold found by an architecture search (``alphaqchip search``) join the
test netlists (and with ``layout.search_train=true`` the training netlists):
search -> layout -> verification, so the search's best architectures are judged
at their best layout.

Results stay TOY while their inputs are; the layout proxy's decoupling residual is
itself a TOY constant.
"""

from __future__ import annotations

import json
import logging
import shutil
import sys
import time
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip import TOY_BANNER
from alphaqchip.architectures import build_candidate
from alphaqchip.architectures.base import Override
from alphaqchip.config import AppConfig, ConfigError, load_architecture, parse_temperature
from alphaqchip.core.units import UnitError, convert_scalar, parse_quantity_string
from alphaqchip.data.store import RunStore
from alphaqchip.layout.config import LayoutConfig, LayoutDesign
from alphaqchip.layout.netlist import LayoutNetlist, link_coupling, netlist_from_evaluation
from alphaqchip.workflows.evaluate_candidate import build_pipeline

log = logging.getLogger(__name__)

ACTIONS = ("baselines", "pretrain", "train", "evaluate", "verify")
LAYOUT_SCHEMA = "alphaqchip.layout/1"
INTERRUPTED = "interrupted"


def require_torch() -> None:
    try:
        import torch  # noqa: F401
    except ImportError as exc:
        raise ConfigError("the layout agent needs PyTorch: pip install -e '.[layout]'") from exc


def _slug(text: str) -> str:
    keep = "".join(ch.lower() if ch.isalnum() else "-" for ch in text)
    return "-".join(part for part in keep.split("-") if part)[:60]


def _progress(message: str) -> None:
    print(message, file=sys.stderr, flush=True)


@dataclass
class LayoutTask:
    name: str
    design: LayoutDesign
    distance: int
    candidate: Any
    evaluation: Any
    netlist: LayoutNetlist


@dataclass
class MethodResult:
    method: str
    positions: np.ndarray  # (N, 2) in units of the reference pitch
    metrics: dict[str, float]
    extra: dict[str, Any] = field(default_factory=dict)


@dataclass
class LayoutOutcome:
    report: str
    summary: dict[str, Any]
    contains_toy: bool
    warnings: list[str] = field(default_factory=list)


# ------------------------------------------------------------------ netlists
def design_overrides(raw: dict[str, Any]) -> dict[str, Override]:
    """Builder overrides from YAML: '2 nm' -> Override(2, unit='nm'); {value, unit}; plain."""
    out: dict[str, Override] = {}
    for path, value in raw.items():
        if isinstance(value, dict) and "value" in value:
            out[path] = Override(
                value["value"], unit=value.get("unit"), mode=value.get("mode", "design_choice")
            )
        elif isinstance(value, str):
            try:
                number, unit = parse_quantity_string(value)
            except (UnitError, ValueError):
                out[path] = Override(value)
            else:
                out[path] = Override(number, unit=unit or None)
        else:
            out[path] = Override(value)
    return out


def build_tasks(
    cfg: AppConfig,
    designs: Sequence[LayoutDesign],
    distances: Sequence[int],
    profile: str = "local",
    config_dir: str | None = None,
) -> list[LayoutTask]:
    """Evaluate each design with the pipeline and build its netlist for each distance."""
    lc = _layout(cfg)
    if not designs:
        raise ConfigError("layout.designs is empty")
    pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
    scenario = cfg.scenario_temperature()
    tasks = []
    for design in designs:
        arch = load_architecture(design.architecture, profile, config_dir)
        overrides = design_overrides(design.overrides)
        temperature = (
            parse_temperature(design.temperature) if design.temperature is not None else scenario
        )
        candidate = build_candidate(arch, overrides=overrides or None, temperature=temperature)
        evaluation = pipeline.evaluate(candidate, n_samples=lc.n_samples, seed=cfg.seed)
        min_spacing = None
        if design.min_spacing is not None:
            value, unit = parse_quantity_string(design.min_spacing)
            min_spacing = convert_scalar(value, unit or "m", "m")
        for d in distances:
            netlist = netlist_from_evaluation(
                candidate,
                evaluation,
                distance=d,
                field_direction=design.field_direction,
                min_spacing_fraction=lc.min_spacing_fraction,
                min_spacing_m=min_spacing,
                crosstalk_suppression=lc.crosstalk_suppression,
            )
            tasks.append(
                LayoutTask(f"{design.name} d={d}", design, d, candidate, evaluation, netlist)
            )
    return tasks


def designs_from_search(
    run_dir: str | Path,
    top: int,
    profile: str = "local",
    config_dir: str | None = None,
    rank_by: str = "out.qec.p_eff_over_threshold",
) -> list[LayoutDesign]:
    """The ``top`` distinct designs of a search run nearest to threshold that have a
    near-field link, rebuilt exactly from their genomes and the run's search space."""
    import yaml

    from alphaqchip.data.store import read_table
    from alphaqchip.optimization.search_space import Genome
    from alphaqchip.workflows.search import SearchRunner

    run = Path(run_dir).expanduser()
    if not (run / "evaluations.parquet").is_file() or not (run / "config.yaml").is_file():
        raise ConfigError(f"{run}: not a search run directory (config.yaml, evaluations.parquet)")
    search_cfg = AppConfig.model_validate(yaml.safe_load((run / "config.yaml").read_text()))
    runner = SearchRunner(search_cfg, profile=profile, config_dir=config_dir)
    scenario = search_cfg.scenario_temperature()
    rows = [
        r
        for r in read_table(run / "evaluations.parquet")
        if r.get(rank_by) is not None and np.isfinite(r[rank_by]) and r.get("architecture_option")
    ]
    rows.sort(key=lambda r: r[rank_by])
    families = [f.architecture for f in runner.space.families]
    designs: list[LayoutDesign] = []
    seen: set[str] = set()
    for r in rows:
        if r["physics_hash"] in seen or r["architecture_option"] not in families:
            continue
        family = families.index(r["architecture_option"])
        names = {v.path for v in runner.space.families[family].variables}
        values = {k[4:]: v for k, v in r.items() if k.startswith("var.") and k[4:] in names}
        genome = Genome(family=family, values=values)
        try:
            link_coupling(runner.candidate(genome))
        except ValueError:
            continue  # no near-field link (e.g. photonic): nothing to lay out
        seen.add(r["physics_hash"])
        overrides = {
            path: {"value": o.value, "unit": o.unit, "mode": o.mode}
            for path, o in runner.space.overrides(genome).items()
        }
        designs.append(
            LayoutDesign(
                architecture=r["architecture_option"],
                overrides=overrides,
                temperature=None if scenario is None else f"{scenario.value} {scenario.unit}",
                label=f"search #{len(designs) + 1}: {r['candidate_name']} "
                f"({rank_by.removeprefix('out.')} {r[rank_by]:.3g})",
            )
        )
        if len(designs) >= top:
            break
    if not designs:
        raise ConfigError(f"{run}: no design with a near-field link to lay out")
    return designs


def _with_search(
    cfg: AppConfig, designs: list[LayoutDesign], train: bool, profile: str, config_dir: str | None
) -> list[LayoutDesign]:
    lc = _layout(cfg)
    if not lc.search_run or (train and not lc.search_train):
        return designs
    return [*designs, *designs_from_search(lc.search_run, lc.search_top, profile, config_dir)]


def _layout(cfg: AppConfig) -> LayoutConfig:
    if cfg.layout is None:
        raise ConfigError("choose a layout configuration, e.g. layout=default")
    return cfg.layout


# ------------------------------------------------------------------ baselines
def baseline_results(
    task: LayoutTask, env: Any, lc: LayoutConfig, rng: np.random.Generator
) -> dict[str, MethodResult]:
    import torch

    from alphaqchip.layout.baselines import anneal, greedy_coupling, lattice_search
    from alphaqchip.layout.proxy import LayoutProxy, ProxyWeights

    b = lc.baselines
    # annealing and lattice search run many small batched steps: on Apple GPUs (MPS)
    # the kernel-launch overhead dominates, so they run on the CPU there
    proxy = (
        LayoutProxy(task.netlist, "cpu", ProxyWeights(area=lc.area_weight))
        if env.device.type == "mps"
        else env.proxy
    )

    def metrics(pos: np.ndarray) -> dict[str, float]:
        tensor = torch.as_tensor(np.asarray(pos)[None], dtype=torch.float32, device=proxy.device)
        with torch.no_grad():
            return {k: float(v[0]) for k, v in proxy.evaluate_units(tensor).items()}

    results: dict[str, MethodResult] = {}
    start = time.perf_counter()
    regular = task.netlist.regular_positions(1.0)
    results["regular"] = MethodResult("regular", regular, metrics(regular))
    bound = env.half_size
    params, lattice, lattice_m = lattice_search(
        proxy, b.lattice_samples, b.lattice_rounds, rng, max_scale=2.0 * bound, bound=bound
    )
    results["lattice"] = MethodResult(
        "lattice",
        lattice,
        lattice_m,
        {"params": params.to_dict(), "seconds": time.perf_counter() - start},
    )
    start = time.perf_counter()
    greedy = greedy_coupling(env).cpu().numpy().astype(float)
    results["greedy"] = MethodResult(
        "greedy", greedy, metrics(greedy), {"seconds": time.perf_counter() - start}
    )
    start = time.perf_counter()
    with torch.no_grad():
        rnd = env.random_rollout(b.random_samples)
        cost = proxy.evaluate_units(rnd.to(proxy.device))["cost"]
    i = int(torch.argmin(cost))
    best_random = rnd[i].cpu().numpy().astype(float)
    results[f"random (best of {b.random_samples})"] = MethodResult(
        "random", best_random, metrics(best_random), {"seconds": time.perf_counter() - start}
    )
    if b.anneal_steps:
        start = time.perf_counter()
        init = env.random_rollout(b.anneal_chains).cpu().numpy()
        pos, cost_a = anneal(proxy, init, steps=b.anneal_steps, rng=rng, bound=bound)
        k = int(np.argmin(cost_a))
        results["anneal"] = MethodResult(
            "anneal",
            pos[k],
            metrics(pos[k]),
            {"seconds": time.perf_counter() - start, "chains": b.anneal_chains},
        )
        start = time.perf_counter()
        init = np.repeat(lattice[None], b.anneal_chains, axis=0)
        pos, cost_a = anneal(
            proxy, init, steps=b.anneal_steps, rng=rng, t_start=0.01, sigma_start=0.1, bound=bound
        )
        k = int(np.argmin(cost_a))
        results["lattice + anneal"] = MethodResult(
            "lattice + anneal", pos[k], metrics(pos[k]), {"seconds": time.perf_counter() - start}
        )
    return results


# ------------------------------------------------------------------ outputs
def layout_record(task: LayoutTask, result: MethodResult) -> dict[str, Any]:
    p = task.netlist.physics
    return {
        "schema": LAYOUT_SCHEMA,
        "banner": TOY_BANNER if task.evaluation.contains_toy else None,
        "contains_toy": bool(task.evaluation.contains_toy),
        "task": task.name,
        "design": task.design.model_dump(mode="json"),
        "candidate_id": task.candidate.id,
        "distance": task.distance,
        "method": result.method,
        "positions_m": (np.asarray(result.positions) * p.reference_pitch_m).tolist(),
        "kinds": task.netlist.kinds.tolist(),
        "edges": task.netlist.edges.tolist(),
        "physics": {k: getattr(p, k) for k in p.__dataclass_fields__},
        "metrics": result.metrics,
        "extra": result.extra,
    }


def _fmt(x: float, digits: int = 4) -> str:
    if x is None or not np.isfinite(x):
        return "-"
    return f"{x:.{digits}g}"


def results_table(task: LayoutTask, results: dict[str, MethodResult]) -> str:
    reference = results["regular"].metrics["cost"] if "regular" in results else float("nan")
    j_ref = task.netlist.physics.reference_coupling_hz
    head = (
        "| method | cost | vs regular | log10(p_eff/p_th) | p_eff | p_2q | p_crosstalk | p_idle "
        "| round time (s) | area | slowest J / design J |\n|---|" + "---|" * 10
    )
    lines = [head]
    for name, r in sorted(results.items(), key=lambda kv: kv[1].metrics["cost"]):
        m = r.metrics
        lines.append(
            f"| {name} | {m['cost']:.4f} | {m['cost'] - reference:+.4f} | {m['margin']:.4f} "
            f"| {_fmt(m['p_eff'])} | {_fmt(m['p_2q'])} | {_fmt(m['p_crosstalk'], 3)} "
            f"| {_fmt(m['p_idle'])} | {_fmt(m['t_round'], 3)} | {m['area']:.3f} "
            f"| {_fmt(m['J_edge_min'] / j_ref, 3)} |"
        )
    return "\n".join(lines)


def task_header(task: LayoutTask, env: Any) -> str:
    p = task.netlist.physics
    field_text = ", ".join(f"{x:.2f}" for x in p.field_direction)
    return (
        f"## {task.name}\n\n"
        f"- design: {task.candidate.name} (`{task.design.architecture}`)\n"
        f"- field direction (chip plane = xy): ({field_text}); coupling law: {p.coupling_law}; "
        f"surface-code law: {p.law_source}\n"
        f"- design pitch {p.reference_pitch_m:.3g} m, minimum spacing {p.min_spacing_m:.3g} m, "
        f"design coupling {p.reference_coupling_hz:.4g} Hz; canvas {env.grid} x {env.grid} "
        f"(cell {env.cell:.3f} pitch); crosstalk residual after decoupling "
        f"{p.crosstalk_suppression:g} (TOY)\n"
    )


def write_task_outputs(
    store: RunStore | None, task: LayoutTask, results: dict[str, MethodResult]
) -> list[str]:
    if store is None:
        return []
    from alphaqchip.layout.plots import plot_layouts

    slug = _slug(task.name)
    for result_name, result in results.items():
        store.write_json(f"layouts/{slug}/{_slug(result_name)}.json", layout_record(task, result))
    path = plot_layouts(
        task.netlist,
        {
            k: (v.positions, v.metrics)
            for k, v in sorted(results.items(), key=lambda kv: kv[1].metrics["cost"])
        },
        store.path / "plots" / f"{slug}.png",
        f"{task.name} ({TOY_BANNER})" if task.evaluation.contains_toy else task.name,
    )
    if path is not None:
        store.register_file(path, "png")
        return [str(path)]
    return []


# ------------------------------------------------------------------ verification
def verify_layouts(
    cfg: AppConfig, task: LayoutTask, layouts: dict[str, np.ndarray]
) -> dict[str, dict[str, Any]]:
    """Full-pipeline evaluation of layouts (pitch units) of one task."""
    from alphaqchip.layout.verify import apply_layout, compare, layout_effect

    lc = _layout(cfg)
    pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
    _, coupling = link_coupling(task.candidate)
    out = {}
    for method, pos in layouts.items():
        effect = layout_effect(
            task.netlist, np.asarray(pos) * task.netlist.physics.reference_pitch_m
        )
        candidate = apply_layout(task.candidate, effect, _slug(method))
        evaluation = pipeline.evaluate(
            candidate,
            n_samples=lc.n_samples,
            seed=cfg.seed,
            common_random_numbers=task.evaluation.physics_hash,
        )
        out[method] = {
            "effect": effect.to_dict(),
            "rows": compare(task.evaluation, evaluation, coupling.id),
            "contains_toy": evaluation.contains_toy,
            "flags": [f for f in evaluation.flags if "layout" in f or "crosstalk" in f],
        }
    return out


def verification_table(verified: dict[str, dict[str, Any]]) -> str:
    if not verified:
        return ""
    methods = list(verified)
    first = verified[methods[0]]["rows"]
    lines = [
        "| quantity | design (pipeline) | " + " | ".join(methods) + " |",
        "|---|---|" + "---|" * len(methods),
    ]
    for i, row in enumerate(first):
        values = [_fmt(verified[m]["rows"][i]["layout"]) for m in methods]
        lines.append(f"| {row['quantity']} | {_fmt(row['design'])} | " + " | ".join(values) + " |")
    effects = [
        "| layout input | " + " | ".join(methods) + " |",
        "|---|" + "---|" * len(methods),
    ]
    for key in ("coupling_factor", "p_crosstalk", "area_ratio"):
        effects.append(
            f"| {key} | " + " | ".join(_fmt(verified[m]["effect"][key]) for m in methods) + " |"
        )
    return "\n".join(effects) + "\n\n" + "\n".join(lines)


# ------------------------------------------------------------------ actions
def run_layout(
    action: str,
    cfg: AppConfig,
    *,
    profile: str = "local",
    config_dir: str | None = None,
    store: RunStore | None = None,
    progress: Callable[[str], None] | None = _progress,
) -> LayoutOutcome:
    if action not in ACTIONS:
        raise ConfigError(f"unknown layout action {action!r} (choose from {', '.join(ACTIONS)})")
    require_torch()
    actions: dict[str, Callable[..., LayoutOutcome]] = {
        "baselines": _run_baselines,
        "pretrain": _run_pretrain,
        "train": _run_train,
        "evaluate": _run_evaluate,
        "verify": _run_verify,
    }
    return actions[action](cfg, profile, config_dir, store, progress or (lambda _m: None))


def _device_and_seed(cfg: AppConfig) -> tuple[Any, int]:
    from alphaqchip.layout.proxy import resolve_device

    lc = _layout(cfg)
    return resolve_device(lc.device), lc.seed if lc.seed is not None else cfg.seed


def _scratch(cfg: AppConfig) -> Path:
    path = Path(cfg.paths.scratch).expanduser() / "layout" / _slug(_layout(cfg).name)
    path.mkdir(parents=True, exist_ok=True)
    return path


def _banner(contains_toy: bool) -> str:
    return f"**{TOY_BANNER}**\n\n" if contains_toy else ""


def _run_baselines(
    cfg: AppConfig,
    profile: str,
    config_dir: str | None,
    store: RunStore | None,
    progress: Callable[[str], None],
) -> LayoutOutcome:
    from alphaqchip.layout.env import PlacementEnv

    lc = _layout(cfg)
    device, seed = _device_and_seed(cfg)
    rng = np.random.default_rng(seed)
    designs = _with_search(cfg, lc.test_designs(), False, profile, config_dir)
    tasks = build_tasks(cfg, designs, lc.test_distances(), profile, config_dir)
    sections, summary, toy = [], {}, False
    for task in tasks:
        progress(f"baselines: {task.name}")
        env = PlacementEnv(task.netlist, lc.canvas, device, lc.area_weight)
        results = baseline_results(task, env, lc, rng)
        write_task_outputs(store, task, results)
        toy = toy or task.evaluation.contains_toy
        sections.append(task_header(task, env) + "\n" + results_table(task, results))
        summary[task.name] = {k: r.metrics["cost"] for k, r in results.items()}
    report = f"# Layout baselines: {lc.name}\n\n{_banner(toy)}device: {device}\n\n" + "\n\n".join(
        sections
    )
    if store is not None:
        store.write_text("report.md", report + "\n")
        store.write_json("results.json", summary)
    return LayoutOutcome(report, {"costs": summary, "device": str(device)}, toy)


def _run_pretrain(
    cfg: AppConfig,
    profile: str,
    config_dir: str | None,
    store: RunStore | None,
    progress: Callable[[str], None],
) -> LayoutOutcome:
    import torch

    from alphaqchip.layout.train import pretrain_encoder

    lc = _layout(cfg)
    device, seed = _device_and_seed(cfg)
    designs = _with_search(cfg, lc.designs, True, profile, config_dir)
    tasks = build_tasks(cfg, designs, lc.distances, profile, config_dir)
    start = time.perf_counter()
    checkpoint, history = pretrain_encoder(lc, [t.netlist for t in tasks], device, seed, progress)
    seconds = time.perf_counter() - start
    path = _scratch(cfg) / "encoder.pt"
    torch.save(checkpoint, path)
    if store is not None:
        target = store.path / "checkpoints" / "encoder.pt"
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)
        store.register_file(target, "checkpoint")
        store.write_jsonl("pretrain_history.jsonl", history)
    toy = any(t.evaluation.contains_toy for t in tasks)
    first, last = history[0], history[-1]
    report = (
        f"# Layout encoder pre-training: {lc.name}\n\n{_banner(toy)}"
        f"device {device}; {checkpoint['placements']} labelled placements from "
        f"{len(tasks)} netlists x {lc.pretrain.netlists} variants; "
        f"{lc.pretrain.epochs} epochs in {seconds:.0f} s\n\n"
        f"validation MSE (standardised targets {', '.join(checkpoint['targets'])}): "
        f"{first['val_mse']:.4f} (epoch 0) -> {last['val_mse']:.4f} (epoch {last['epoch']})\n\n"
        f"encoder: {path}\nuse it with: layout.encoder={path}\n"
    )
    if store is not None:
        store.write_text("report.md", report)
    return LayoutOutcome(
        report,
        {
            "encoder": str(path),
            "val_mse_first": first["val_mse"],
            "val_mse_last": last["val_mse"],
            "seconds": seconds,
        },
        toy,
    )


def _make_trainer(cfg: AppConfig, tasks: list[LayoutTask], scratch: Path | None) -> Any:
    from alphaqchip.layout.train import PPOTrainer

    lc = _layout(cfg)
    device, seed = _device_and_seed(cfg)
    return PPOTrainer(
        lc,
        [t.netlist for t in tasks],
        [t.name for t in tasks],
        device,
        seed,
        metrics_path=None if scratch is None else scratch / "metrics.jsonl",
        checkpoint_dir=scratch,
    )


def _run_train(
    cfg: AppConfig,
    profile: str,
    config_dir: str | None,
    store: RunStore | None,
    progress: Callable[[str], None],
) -> LayoutOutcome:
    from alphaqchip.layout.train import GracefulStop, resolve_checkpoint

    lc = _layout(cfg)
    scratch = _scratch(cfg)
    designs = _with_search(cfg, lc.designs, True, profile, config_dir)
    tasks = build_tasks(cfg, designs, lc.distances, profile, config_dir)
    trainer = _make_trainer(cfg, tasks, scratch)
    checkpoint = resolve_checkpoint(lc.resume, scratch)
    notes = []
    if checkpoint is not None:
        trainer.load(checkpoint)
        notes.append(f"resumed from {checkpoint} at iteration {trainer.iteration}")
    else:
        if (scratch / "metrics.jsonl").exists():
            (scratch / "metrics.jsonl").unlink()
        if lc.encoder:
            trainer.load_encoder(Path(lc.encoder).expanduser())
            notes.append(f"encoder initialised from {lc.encoder}")
    for note in notes:
        progress(note)
    start = time.perf_counter()

    def report_row(row: dict[str, Any]) -> None:
        progress(
            f"it {row['iteration']:5d} {row['netlist'][:40]:40s} cost mean {row['cost_mean']:.4f} "
            f"min {row['cost_min']:.4f} (regular {row['reference_cost']:.4f}) "
            f"kl {row['approx_kl']:.4f} ent {row['entropy']:.2f} {row['seconds']:.1f}s"
        )

    with GracefulStop() as stop:
        trainer.train(stop=stop, callback=report_row)
    seconds = time.perf_counter() - start
    if store is not None:
        target = store.path / "checkpoints" / "policy.pt"
        trainer.save(target)
        store.register_file(target, "checkpoint")
        if (scratch / "metrics.jsonl").exists():
            shutil.copy2(scratch / "metrics.jsonl", store.path / "metrics.jsonl")
            store.register_file(store.path / "metrics.jsonl", "jsonl")
    if trainer.iteration < lc.ppo.iterations:
        report = (
            f"# Layout training interrupted at iteration {trainer.iteration} "
            f"of {lc.ppo.iterations}\n\ncheckpoint: {scratch / 'latest.pt'}\n"
            "resume with: layout.resume=auto (same layout.name)\n"
        )
        return LayoutOutcome(
            report,
            {
                "status": INTERRUPTED,
                "iteration": trainer.iteration,
                "checkpoint": str(scratch / "latest.pt"),
            },
            True,
        )
    outcome = _evaluate(cfg, trainer, tasks, profile, config_dir, store, progress)
    outcome.summary.update(
        {
            "status": "completed",
            "iterations": trainer.iteration,
            "train_seconds": seconds,
            "notes": notes,
        }
    )
    outcome.report = outcome.report.replace(
        "\n\n",
        f"\n\ntraining: {trainer.iteration} PPO iterations in {seconds:.0f} s this run; "
        + "; ".join(notes or ["from scratch"])
        + "\n\n",
        1,
    )
    if store is not None:
        store.write_text("report.md", outcome.report + "\n")
    return outcome


def _run_evaluate(
    cfg: AppConfig,
    profile: str,
    config_dir: str | None,
    store: RunStore | None,
    progress: Callable[[str], None],
) -> LayoutOutcome:
    from alphaqchip.layout.train import resolve_checkpoint

    lc = _layout(cfg)
    if not lc.policy:
        raise ConfigError("set layout.policy to a trained checkpoint (file or run directory)")
    path = resolve_checkpoint(lc.policy, _scratch(cfg))
    assert path is not None
    designs = _with_search(cfg, lc.designs, True, profile, config_dir)
    tasks = build_tasks(cfg, designs, lc.distances, profile, config_dir)
    trainer = _make_trainer(cfg, tasks, None)
    trainer.load(path)
    progress(f"policy {path} (iteration {trainer.iteration})")
    outcome = _evaluate(cfg, trainer, tasks, profile, config_dir, store, progress)
    if store is not None:
        store.write_text("report.md", outcome.report + "\n")
    return outcome


def _evaluate(
    cfg: AppConfig,
    trainer: Any,
    train_tasks: list[LayoutTask],
    profile: str,
    config_dir: str | None,
    store: RunStore | None,
    progress: Callable[[str], None],
) -> LayoutOutcome:
    """Agent versus baselines on the test netlists, and full-pipeline verification."""
    from alphaqchip.layout.baselines import anneal
    from alphaqchip.layout.proxy import LayoutProxy, ProxyWeights
    from alphaqchip.layout.train import PPOTrainer

    lc = _layout(cfg)
    device, seed = _device_and_seed(cfg)
    rng = np.random.default_rng(seed + 1)
    known = {t.name: t for t in train_tasks}
    designs = _with_search(cfg, lc.test_designs(), False, profile, config_dir)
    tests = build_tasks(cfg, designs, lc.test_distances(), profile, config_dir)
    sections, summary, toy = [], {}, False
    k = lc.evaluation.samples
    for task in tests:
        progress(f"evaluate: {task.name}{' (zero-shot)' if task.name not in known else ''}")
        env = trainer.env(task.name, task.netlist)
        results = baseline_results(task, env, lc, rng)
        g_pos, g_m, s_pos, s_m = trainer.best_layout(env, k)
        results["agent (greedy)"] = MethodResult("agent (greedy)", g_pos, g_m)
        results[f"agent (best of {k})"] = MethodResult(f"agent (best of {k})", s_pos, s_m)
        seen = trainer.best.get(task.name)
        if seen is not None:
            pos = np.asarray(seen["positions"])
            results["agent (best in training)"] = MethodResult(
                "agent (best in training)",
                pos,
                _metrics(env, pos),
                {"iteration": seen["iteration"]},
            )
        if lc.evaluation.finetune_iterations:
            ft_cfg = lc.model_copy(
                update={
                    "ppo": lc.ppo.model_copy(
                        update={"iterations": lc.evaluation.finetune_iterations}
                    )
                }
            )
            tuner = PPOTrainer(ft_cfg, [task.netlist], [task.name], device, seed + 2)
            tuner.policy.load_state_dict(trainer.policy.state_dict())
            tuner.train()
            _, _, f_pos, f_m = tuner.best_layout(tuner.env(task.name, task.netlist), k)
            results["agent fine-tuned"] = MethodResult("agent fine-tuned", f_pos, f_m)
        agent = min(
            (r for n, r in results.items() if n.startswith("agent")),
            key=lambda r: r.metrics["cost"],
        )
        if lc.evaluation.refine_steps:
            init = np.repeat(agent.positions[None], 8, axis=0)
            refine_proxy = (
                env.proxy
                if env.device.type != "mps"
                else LayoutProxy(task.netlist, "cpu", ProxyWeights(area=lc.area_weight))
            )
            pos, cost = anneal(
                refine_proxy,
                init,
                steps=lc.evaluation.refine_steps,
                rng=rng,
                t_start=0.01,
                sigma_start=0.1,
                bound=env.half_size,
            )
            j = int(np.argmin(cost))
            results["agent + anneal"] = MethodResult(
                "agent + anneal", pos[j], _metrics(env, pos[j])
            )
        write_task_outputs(store, task, results)
        best_agent = min(
            (r for n, r in results.items() if n.startswith("agent")),
            key=lambda r: r.metrics["cost"],
        )
        best_name = next(n for n, r in results.items() if r is best_agent)
        progress(f"verify: {task.name} (full pipeline)")
        verified = verify_layouts(
            cfg,
            task,
            {
                "regular": results["regular"].positions,
                "lattice": results["lattice"].positions,
                best_name: best_agent.positions,
            },
        )
        toy = toy or task.evaluation.contains_toy
        sections.append(
            task_header(task, env)
            + ("- zero-shot (not a training netlist)\n" if task.name not in known else "")
            + "\n"
            + results_table(task, results)
            + "\n\n### Full pipeline with the layout\n\n"
            + verification_table(verified)
        )
        summary[task.name] = {
            "costs": {n: r.metrics["cost"] for n, r in results.items()},
            "verified": {
                m: {row["key"]: row["layout"] for row in v["rows"]} for m, v in verified.items()
            },
            "design": {row["key"]: row["design"] for row in next(iter(verified.values()))["rows"]},
            "zero_shot": task.name not in known,
        }
    report = (
        f"# Layout agent: {lc.name}\n\n{_banner(toy)}device: {device}; seed {seed}\n\n"
        + "\n\n".join(sections)
    )
    if store is not None:
        store.write_json("results.json", summary)
    return LayoutOutcome(report, {"tasks": summary, "device": str(device)}, toy)


def _metrics(env: Any, pos: np.ndarray) -> dict[str, float]:
    import torch

    tensor = torch.as_tensor(np.asarray(pos)[None], dtype=torch.float32, device=env.device)
    with torch.no_grad():
        return {k: float(v[0]) for k, v in env.proxy.evaluate_units(tensor).items()}


def _run_verify(
    cfg: AppConfig,
    profile: str,
    config_dir: str | None,
    store: RunStore | None,
    progress: Callable[[str], None],
) -> LayoutOutcome:
    lc = _layout(cfg)
    if not lc.layout_file:
        raise ConfigError("set layout.layout_file to a layout JSON written by the layout agent")
    record = json.loads(Path(lc.layout_file).expanduser().read_text())
    if record.get("schema") != LAYOUT_SCHEMA:
        raise ConfigError(f"{lc.layout_file}: not a layout file ({LAYOUT_SCHEMA})")
    design = LayoutDesign.model_validate(record["design"])
    task = build_tasks(cfg, [design], [int(record["distance"])], profile, config_dir)[0]
    pitch = task.netlist.physics.reference_pitch_m
    positions = np.asarray(record["positions_m"], dtype=float) / pitch
    if positions.shape != (task.netlist.n_nodes, 2):
        raise ConfigError(f"{lc.layout_file}: layout does not match the netlist of {task.name}")
    method = str(record.get("method", "layout"))
    verified = verify_layouts(
        cfg, task, {"regular": task.netlist.regular_positions(1.0), method: positions}
    )
    toy = task.evaluation.contains_toy
    report = (
        f"# Layout verification: {task.name}\n\n{_banner(toy)}layout file: {lc.layout_file}\n"
        f"physics: {task.netlist.physics.law_source}\n\n" + verification_table(verified)
    )
    if store is not None:
        store.write_text("report.md", report + "\n")
        store.write_json("verification.json", verified)
    return LayoutOutcome(report, {"verified": {m: v["effect"] for m, v in verified.items()}}, toy)
