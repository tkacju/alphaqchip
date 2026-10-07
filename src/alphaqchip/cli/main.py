"""``alphaqchip`` command line.

Examples::

    alphaqchip evaluate architecture=fullerene/full_15n_c60 temperature=300
    alphaqchip search search=toy_room_temperature
    alphaqchip demo
    alphaqchip slurm-generate experiment=nequip_fullerene
    alphaqchip --profile hpc search search=toy_room_temperature seed=7
    alphaqchip list architectures
    alphaqchip show-config architecture=sic/sic_vsi
    alphaqchip dossier architecture=fullerene/n15_c60_literature physics=circuit
    alphaqchip campaign run campaign=room_temperature
    alphaqchip ui                     # local web UI on http://127.0.0.1:8765/
    alphaqchip layout baselines layout=anisotropic_sic
    alphaqchip layout train layout=anisotropic_sic layout.device=mps

Positional ``key=value`` arguments are Hydra overrides applied to
``configs/<profile>.yaml``.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
import traceback
from collections.abc import Callable, Sequence
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml

from alphaqchip import TOY_BANNER, __version__
from alphaqchip.cli.db import add_db_parser
from alphaqchip.config import AppConfig, ConfigError, list_options, load_config
from alphaqchip.core.provenance import capture_environment, config_hash
from alphaqchip.core.redaction import redact_environment
from alphaqchip.data.schemas import RunRecord, evaluation_row
from alphaqchip.data.store import RunStore
from alphaqchip.databases.http import NetworkError
from alphaqchip.databases.materials_project import APIKeyError

log = logging.getLogger("alphaqchip")


def _slug(text: str) -> str:
    keep = "".join(ch.lower() if ch.isalnum() else "-" for ch in text)
    return "-".join(part for part in keep.split("-") if part)[:40]


class RunContext:
    """Creates the run directory and writes the run record (also on failure)."""

    def __init__(
        self,
        args: argparse.Namespace,
        cfg: AppConfig,
        raw: dict[str, Any],
        command: str,
        name: str | None,
    ) -> None:
        self.args, self.cfg, self.raw, self.command = args, cfg, raw, command
        self.start = time.perf_counter()
        self.started_at = datetime.now(UTC)
        self.environment = capture_environment()
        self.store = (
            RunStore(cfg.paths.results, command, name=_slug(name) if name else None)
            if cfg.run.write_artifacts and not args.no_write
            else None
        )
        if self.store is not None:
            self.store.write_yaml("config.yaml", raw)

    def finish(
        self,
        *,
        contains_toy: bool,
        summary: dict[str, Any],
        warnings: Sequence[str] = (),
        error: str | None = None,
    ) -> None:
        if self.store is None:
            return
        record = RunRecord(
            run_id=self.store.run_id,
            command=self.command,
            argv=sys.argv,
            status="failed" if error else "completed",
            started_at=self.started_at,
            finished_at=datetime.now(UTC),
            walltime_s=time.perf_counter() - self.start,
            profile=self.cfg.profile,
            config=self.raw,
            config_hash=config_hash(self.raw),
            environment=self.environment,
            contains_toy=contains_toy,
            banner=TOY_BANNER if contains_toy else None,
            summary=summary,
            warnings=list(warnings),
            error=error,
        )
        self.store.finalize(record)


# ------------------------------------------------------------------ commands
def cmd_evaluate(args: argparse.Namespace) -> int:
    from alphaqchip.reporting import evaluation_report, fmt, scaling_report, table
    from alphaqchip.workflows.evaluate_architecture import evaluate_architecture

    cfg, raw = load_config(args.overrides, args.profile, args.config_dir)
    run = RunContext(args, cfg, raw, "evaluate", cfg.run.name or cfg.architecture.name)
    scan = [int(d) for d in args.scan_distances.split(",")] if args.scan_distances else []
    try:
        result = evaluate_architecture(cfg, scan_distances=scan)
    except Exception as exc:
        error = redact_environment(f"{type(exc).__name__}: {exc}")
        run.finish(contains_toy=True, summary={}, error=error)
        raise
    ev = result.evaluation
    report = evaluation_report(ev) + "\n" + scaling_report(ev)
    if scan:
        rows = [
            [
                str(d),
                fmt(s.outputs["qec.logical_error_per_round"].value),
                fmt(s.outputs["cost.total_per_logical_qubit"].value, "USD"),
            ]
            for d, s in result.distance_scan
        ]
        report += "\n\nDistance scan (medians):\n" + table(
            ["d", "logical error / round", "cost / logical qubit"], rows
        )
    print(report)
    if run.store is not None:
        store = run.store
        store.write_json("candidate.json", result.candidate)
        store.write_json("evaluation.json", ev)
        evals = [ev] + [s for _, s in result.distance_scan]
        store.write_table(
            "evaluations.parquet", [evaluation_row(e, cfg.search.objectives) for e in evals]
        )
        store.write_text("report.txt", report + "\n")
        run.finish(
            contains_toy=ev.contains_toy,
            summary={
                "candidate_id": ev.candidate_id,
                "feasible": ev.feasible,
                "objectives": {k: v.value for k, v in ev.objectives.items()},
            },
            warnings=ev.flags,
        )
        print(f"\nrun directory: {store.path}")
    return 0


def cmd_search(args: argparse.Namespace) -> int:
    from alphaqchip.workflows.search import SearchRunner

    cfg, raw = load_config(args.overrides, args.profile, args.config_dir)
    run = RunContext(args, cfg, raw, "search", cfg.run.name or cfg.search.name)
    try:
        runner = SearchRunner(
            cfg, profile=args.profile, config_dir=args.config_dir, store=run.store
        )
        outcome = runner.run()
        outcome = runner.write(outcome, plot=cfg.run.plot)
    except Exception as exc:
        error = redact_environment(f"{type(exc).__name__}: {exc}")
        run.finish(contains_toy=True, summary={}, error=error)
        raise
    print(outcome.report)
    run.finish(
        contains_toy=outcome.contains_toy,
        summary={
            "strategy": cfg.search.strategy,
            "evaluated": len(outcome.points),
            "final_set": len(outcome.final),
            "feasible_in_final_set": int(sum(p.feasible for p in outcome.final)),
            "pareto_front_feasible": int(outcome.pareto_feasible.sum()),
            "artifacts": outcome.artifacts,
        },
    )
    if run.store is not None:
        print(f"\nrun directory: {run.store.path}")
    return 0


def cmd_demo(args: argparse.Namespace) -> int:
    if not any(o.startswith("search=") for o in args.overrides):
        args.overrides = ["search=toy_comparison", *args.overrides]
    return cmd_search(args)


def cmd_dossier(args: argparse.Namespace) -> int:
    from alphaqchip.architectures import build_candidate
    from alphaqchip.dossier import assess, render, score
    from alphaqchip.workflows.evaluate_candidate import build_pipeline

    cfg, raw = load_config(args.overrides, args.profile, args.config_dir)
    run = RunContext(args, cfg, raw, "dossier", cfg.run.name or cfg.architecture.name)
    pipeline = build_pipeline(cfg.physics, cfg.cost, cfg.scaling)
    candidate = build_candidate(cfg.architecture, temperature=cfg.scenario_temperature())
    evaluation = pipeline.evaluate(candidate, n_samples=cfg.sampling.n_samples, seed=cfg.seed)
    results = assess(candidate, evaluation)
    text = render(candidate, evaluation, results)
    print(text)
    s = score(results)
    summary = {
        "candidate_id": candidate.id,
        "critical": s.critical,
        "good": s.good,
        "toy": s.toy,
        "missing": s.missing,
        "end_to_end": s.end_to_end,
    }
    if run.store is not None:
        run.store.write_text("dossier.md", text)
        aspects = [
            {
                "id": r.aspect.id,
                "layer": r.aspect.layer,
                "critical": r.aspect.critical,
                "status": r.status.value,
                "value": r.value,
                "source": r.source,
                "keys": r.keys,
            }
            for r in results
        ]
        run.store.write_json("dossier.json", {**summary, "aspects": aspects})
        print(f"\nrun directory: {run.store.path}")
    run.finish(contains_toy=evaluation.contains_toy, summary=summary)
    return 0


def cmd_campaign(args: argparse.Namespace) -> int:
    from alphaqchip.campaign.run import run_campaign

    if not any(o.startswith("campaign=") for o in args.overrides):
        args.overrides = ["campaign=room_temperature", *args.overrides]
    cfg, raw = load_config(args.overrides, args.profile, args.config_dir)
    assert cfg.campaign is not None
    run = RunContext(args, cfg, raw, f"campaign-{args.action}", cfg.campaign.name)

    def progress(message: str) -> None:
        print(message, file=sys.stderr, flush=True)

    try:
        outcome = run_campaign(
            cfg,
            profile=args.profile,
            config_dir=args.config_dir,
            execute=args.action == "run",
            progress=progress,
        )
    except Exception as exc:
        run.finish(contains_toy=True, summary={}, error=redact_environment(f"{exc}"))
        raise
    print(outcome.report)
    if run.store is not None:
        from alphaqchip.dossier import render, to_dict

        run.store.write_text("report.md", outcome.report)
        run.store.write_json("campaign.json", outcome.summary)
        for i, f in enumerate(outcome.finalists, start=1):
            run.store.write_text(
                f"dossiers/{i:02d}.md", render(f.candidate, f.evaluation, f.dossier)
            )
            run.store.write_json(f"dossiers/{i:02d}.json", to_dict(f.candidate, f.dossier))
        print(f"\nrun directory: {run.store.path}")
    run.finish(contains_toy=outcome.contains_toy, summary=outcome.summary)
    return 0


def cmd_ui(args: argparse.Namespace) -> int:
    from alphaqchip.ui.server import serve

    cfg, _ = load_config(args.overrides, args.profile, args.config_dir)
    serve(
        Path(cfg.paths.results),
        port=args.port,
        open_browser=not args.no_browser,
        profile=args.profile,
        config_dir=args.config_dir,
    )
    return 0


def cmd_layout(args: argparse.Namespace) -> int:
    from alphaqchip.workflows.layout import INTERRUPTED, run_layout

    if not any(o.startswith("layout=") for o in args.overrides):
        args.overrides = ["layout=default", *args.overrides]
    cfg, raw = load_config(args.overrides, args.profile, args.config_dir)
    assert cfg.layout is not None
    run = RunContext(args, cfg, raw, f"layout-{args.action}", cfg.layout.name)
    try:
        outcome = run_layout(
            args.action, cfg, profile=args.profile, config_dir=args.config_dir, store=run.store
        )
    except Exception as exc:
        error = redact_environment(f"{type(exc).__name__}: {exc}")
        run.finish(contains_toy=True, summary={}, error=error)
        raise
    print(outcome.report)
    run.finish(
        contains_toy=outcome.contains_toy, summary=outcome.summary, warnings=outcome.warnings
    )
    if run.store is not None:
        print(f"\nrun directory: {run.store.path}")
    # exit code 4: stopped by a signal with a checkpoint; resubmit with layout.resume=auto
    return 4 if outcome.summary.get("status") == INTERRUPTED else 0


def cmd_slurm_generate(args: argparse.Namespace) -> int:
    from alphaqchip.hpc.slurm import render_sbatch

    cfg, _ = load_config(args.overrides, args.profile, args.config_dir)
    if cfg.experiment is None:
        options = ", ".join(list_options("experiment", args.config_dir))
        raise ConfigError(
            f"choose an experiment, e.g. experiment=nequip_fullerene (available: {options})"
        )
    source = "alphaqchip " + " ".join(sys.argv[1:])
    script = render_sbatch(cfg.slurm, source=source)
    name = cfg.experiment.output_name or cfg.experiment.name
    out = Path(args.output) if args.output else Path(cfg.paths.results) / "slurm" / f"{name}.sbatch"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(script)
    out.chmod(0o755)
    print(script)
    print(f"# written to {out}")
    if cfg.experiment.status != "ready":
        print(f"# NOTE: experiment status is '{cfg.experiment.status}':", file=sys.stderr)
        for note in cfg.experiment.notes:
            print(f"#   - {note}", file=sys.stderr)
    return 0


def cmd_list(args: argparse.Namespace) -> int:
    from alphaqchip.architectures import BUILDERS

    what = args.what
    if what == "builders":
        for name in BUILDERS.names():
            b = BUILDERS.get(name)
            print(f"{name:32s} {b.family.value:40s} {b.description}")
        return 0
    group = {
        "architectures": "architecture",
        "searches": "search",
        "experiments": "experiment",
        "physics": "physics",
        "cost": "cost",
        "layouts": "layout",
    }[what]
    for option in list_options(group, args.config_dir):
        print(option)
    return 0


def cmd_show_config(args: argparse.Namespace) -> int:
    cfg, raw = load_config(args.overrides, args.profile, args.config_dir)
    print(yaml.safe_dump(raw, sort_keys=False))
    print(f"# config hash: {config_hash(raw)}  profile: {cfg.profile}")
    return 0


def cmd_info(args: argparse.Namespace) -> int:
    env = capture_environment()
    print(json.dumps(env.model_dump(mode="json"), indent=2))
    return 0


def cmd_audit_dataset(args: argparse.Namespace) -> int:
    from alphaqchip.atomistics.datasets import audit_extxyz

    audit = audit_extxyz(
        args.path,
        required_species=tuple(args.require_species or ()),
        close_contact_angstrom=args.close_contact,
    )
    print(json.dumps(audit.model_dump(mode="json"), indent=2))
    return 0


# -------------------------------------------------------------------- parser
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="alphaqchip", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--version", action="version", version=f"alphaqchip {__version__}")
    parser.add_argument("--profile", default="local", help="configs/<profile>.yaml (local | hpc)")
    parser.add_argument(
        "--config-dir", default=None, help="configuration directory (default: auto)"
    )
    parser.add_argument("--no-write", action="store_true", help="do not create a run directory")
    parser.add_argument("-v", "--verbose", action="store_true")
    parser.add_argument("--debug", action="store_true", help="show tracebacks")
    sub = parser.add_subparsers(dest="command", required=True)

    def add(
        name: str, func: Callable[[argparse.Namespace], int], help_text: str, overrides: bool = True
    ) -> argparse.ArgumentParser:
        p = sub.add_parser(name, help=help_text)
        if overrides:
            p.add_argument("overrides", nargs="*", help="Hydra overrides key=value")
        p.set_defaults(func=func)
        return p

    p_eval = add("evaluate", cmd_evaluate, "evaluate one architecture")
    p_eval.add_argument(
        "--scan-distances", default=None, help="comma-separated code distances, e.g. 3,5,7"
    )
    add("search", cmd_search, "run a search / comparison")
    add("dossier", cmd_dossier, "every aspect of one design with its status (sourced ... toy)")
    p_campaign = sub.add_parser(
        "campaign", help="discovery campaign: screen, select, escalate by need, report"
    )
    p_campaign.add_argument("action", choices=["run", "plan"])
    p_campaign.add_argument("overrides", nargs="*", help="Hydra overrides key=value")
    p_campaign.set_defaults(func=cmd_campaign)
    p_ui = add("ui", cmd_ui, "local web UI: campaign intake, workload plan, evidence")
    p_ui.add_argument("--port", type=int, default=8765, help="port on 127.0.0.1 (0: any free)")
    p_ui.add_argument("--no-browser", action="store_true", help="do not open a browser")
    p_layout = sub.add_parser(
        "layout", help="AlphaChip-style layout agent (needs the layout extra: torch)"
    )
    p_layout.add_argument(
        "action", choices=["baselines", "pretrain", "train", "evaluate", "verify"]
    )
    p_layout.add_argument("overrides", nargs="*", help="Hydra overrides key=value")
    p_layout.set_defaults(func=cmd_layout)
    add("demo", cmd_demo, "toy comparison of seed architectures with Pareto front")
    p_slurm = add("slurm-generate", cmd_slurm_generate, "render an sbatch script for an experiment")
    p_slurm.add_argument(
        "--output", default=None, help="output path (default: $ALPHAQCHIP_RESULTS/slurm/)"
    )
    p_list = add("list", cmd_list, "list available configs or builders", overrides=False)
    p_list.add_argument(
        "what",
        choices=[
            "architectures",
            "searches",
            "experiments",
            "physics",
            "cost",
            "layouts",
            "builders",
        ],
    )
    add("show-config", cmd_show_config, "print the composed configuration")
    add("info", cmd_info, "print environment / provenance snapshot", overrides=False)
    p_audit = add(
        "audit-dataset", cmd_audit_dataset, "audit an (ext)XYZ dataset (needs ASE)", overrides=False
    )
    p_audit.add_argument("path")
    p_audit.add_argument("--require-species", nargs="*", default=None)
    p_audit.add_argument("--close-contact", type=float, default=None, help="Angstrom")
    add_db_parser(sub)
    return parser


def _fail(message: str, code: int, debug: bool) -> int:
    """Print an error (and with ``--debug`` the traceback) with credentials redacted."""
    print(redact_environment(message), file=sys.stderr)
    if debug:
        print(redact_environment(traceback.format_exc()), file=sys.stderr, end="")
    return code


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(
        level=logging.INFO if args.verbose else logging.WARNING,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    try:
        return int(args.func(args))
    except ConfigError as exc:
        return _fail(f"configuration error: {exc}", 2, args.debug)
    except (NetworkError, APIKeyError) as exc:
        return _fail(f"database access error: {exc}", 3, args.debug)
    except Exception as exc:
        return _fail(f"error: {type(exc).__name__}: {exc}", 1, args.debug)


if __name__ == "__main__":
    raise SystemExit(main())
