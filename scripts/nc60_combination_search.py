#!/usr/bin/env python
"""Placeholder-free search for the best material combinations around 15N@C60.

Every combination (cell design, partner spin, host, routes, geometry, field,
temperature) is built from the real-data library (configs/strict/nc60_library.yaml,
plus hosts from the database screen) and evaluated by the strict evaluation:
circuit-level surface code (Stim + PyMatching) with every unknown replaced by an
explicit bound or requirement (alphaqchip.strict). NSGA-II searches four
objectives: bound, requirement, data coverage, unknowns.

Then the Pareto set is verified at higher precision (more logical errors per
point, three Stim seeds) and the per-unknown requirements of the leading designs
are computed.

    python scripts/nc60_combination_search.py --population 48 --generations 40
    python scripts/nc60_combination_search.py --verify 20 --singles 6     # after a run

Outputs in --out (default results/nc60_combination_search): evaluations.jsonl
(every evaluation), pareto.json, verified.json, summary.json, report.md.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from alphaqchip.strict.evaluate import single_duration_requirements, single_requirements
from alphaqchip.strict.nc60 import Combination, build
from alphaqchip.strict.search import (
    SearchSettings,
    evaluable_partners,
    evaluate_combination,
    library_for,
    pareto_rows,
    run_search,
)

ROOT = Path(__file__).resolve().parents[1]


def _verify(args: tuple[dict[str, Any], int, int, str | None]) -> dict[str, Any]:
    combo_json, target, seed, extra = args
    settings = SearchSettings(target_errors=target, circuit_seed=seed, extra_hosts_path=extra)
    return evaluate_combination(combo_json, settings)


def verify(
    rows: list[dict[str, Any]], target: int, seeds: int, workers: int, extra: str | None
) -> list[dict[str, Any]]:
    jobs = [(r["combination"], target, s, extra) for r in rows for s in range(1, seeds + 1)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(_verify, jobs))
    out = []
    for i, row in enumerate(rows):
        runs = results[i * seeds : (i + 1) * seeds]
        bounds = [r["bound"] for r in runs if r.get("bound") is not None]
        reqs = [
            r["requirement"]
            for r in runs
            if r.get("requirement") is not None and math.isfinite(r["requirement"])
        ]
        out.append(
            {
                **row,
                "verified": {
                    "target_errors": target,
                    "seeds": seeds,
                    "bound": bounds,
                    "requirement": reqs,
                    "verdicts": sorted({r.get("verdict", "") for r in runs}),
                },
            }
        )
    return out


def _singles(args: tuple[dict[str, Any], str | None]) -> dict[str, Any]:
    combo_json, extra = args
    settings = SearchSettings(target_errors=500, extra_hosts_path=extra)
    candidate = build(Combination.model_validate(combo_json), library_for(settings))
    errors = single_requirements(candidate, settings.strict())
    durations = single_duration_requirements(candidate, settings.strict())
    return {**errors, **{f"{k} (s)": v for k, v in durations.items()}}


def fmt(x: Any, spec: str = ".3g") -> str:
    if x is None:
        return "-"
    if isinstance(x, float) and math.isinf(x):
        return "not limiting"
    return format(x, spec)


def spread(values: list[float]) -> str:
    if not values:
        return "-"
    lo, hi = min(values), max(values)
    mean = sum(values) / len(values)
    return f"{mean:.3g} ({lo:.3g}-{hi:.3g})"


def summarise(rows: list[dict[str, Any]]) -> dict[str, Any]:
    by_class: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in rows:
        c = r["combination"]
        key = f"{c['design']} | {c.get('partner') or '-'} | data {c['data']}"
        by_class[key].append(r)
    classes = {}
    for key, group in sorted(by_class.items()):
        valid = [g for g in group if g.get("evaluable")]
        invalid_reasons: dict[str, int] = defaultdict(int)
        for g in group:
            if not g.get("valid", True):
                reason = re.sub(r"[0-9][0-9.]*", "#", g.get("reason", "?"))
                invalid_reasons[reason.split(" (")[0][:70]] += 1
        best = max(valid, key=lambda g: g["bound"], default=None)
        reqs = [
            g["requirement"]
            for g in valid
            if g.get("requirement") is not None and (g.get("bound") or 0) >= 1.0
        ]
        classes[key] = {
            "evaluated": len(group),
            "evaluable": len(valid),
            "reach_threshold_in_bound": sum(1 for g in valid if g["bound"] >= 1.0),
            "best_bound": None if best is None else best["bound"],
            "best_bound_label": None if best is None else best["label"],
            "best_bound_combination": None if best is None else best["combination"],
            "best_requirement": max(reqs, default=None),
            "coverage_range": [
                min((g["coverage_fraction"] for g in valid), default=None),
                max((g["coverage_fraction"] for g in valid), default=None),
            ],
            "invalid": dict(invalid_reasons),
        }
    return classes


def write_report(
    out: Path,
    rows: list[dict[str, Any]],
    pareto: list[dict[str, Any]],
    verified: list[dict[str, Any]],
    singles: dict[str, dict[str, Any]],
    data_gaps: list[str],
    meta: dict[str, Any],
) -> None:
    classes = summarise(rows)
    lines = [
        "# Strict N@C60 combination search",
        "",
        f"{meta['evaluated']} combinations evaluated ({meta['evaluable']} evaluable) in "
        f"{meta['walltime_min']:.0f} min; NSGA-II population {meta['population']}, "
        f"{meta['generations']} generations. No TOY or heuristic value enters any number: "
        "unknown inputs are replaced by an optimistic bound or a requirement.",
        "",
        "## By design and partner",
        "",
        "| design / partner / data | evaluable | reach threshold (bound) | best bound | "
        "best requirement | coverage | invalid genomes |",
        "|---|---|---|---|---|---|---|",
    ]
    for key, c in classes.items():
        cov = c["coverage_range"]
        cov_text = "-" if cov[0] is None else f"{cov[0]:.2f}-{cov[1]:.2f}"
        invalid = "; ".join(f"{k} ({v})" for k, v in c["invalid"].items()) or "-"
        lines.append(
            f"| {key} | {c['evaluable']}/{c['evaluated']} | {c['reach_threshold_in_bound']} | "
            f"{fmt(c['best_bound'])} | {fmt(c['best_requirement'])} | {cov_text} | {invalid} |"
        )
    lines += [
        "",
        "## Pareto set (bound, requirement, coverage, unknowns)",
        "",
        "| combination | pitch (nm) | partner dist. | B (T) | T (K) | bound | requirement | "
        "coverage | unknowns | round (us) |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in sorted(pareto, key=lambda r: -r["bound"]):
        c = r["combination"]
        lines.append(
            f"| {r['label']} | {c['pitch_nm']:.3g} | {fmt(c.get('partner_distance'))} | "
            f"{c['field_T']:.3g} | {c['temperature_K']:.0f} | {fmt(r['bound'])} | "
            f"{fmt(r['requirement'])} | {r['coverage_fraction']:.2f} | {r['unknowns']} | "
            f"{fmt((r['t_round_s'] or 0) * 1e6)} |"
        )
    if verified:
        lines += [
            "",
            "## Verification (Stim, higher precision, three seeds)",
            "",
            "| combination | bound: mean (range) | requirement: mean (range) | verdicts |",
            "|---|---|---|---|",
        ]
        for r in verified:
            v = r["verified"]
            lines.append(
                f"| {r['label']} | {spread(v['bound'])} | {spread(v['requirement'])} | "
                f"{'; '.join(v['verdicts'])} |"
            )
    if singles:
        lines += ["", "## What each unknown alone must reach (others perfect)", ""]
        for label, req in singles.items():
            lines.append(f"**{label}**")
            lines.append("")
            for path, value in sorted(req.items(), key=lambda kv: (kv[1] is None, kv[1] or 0)):
                if path.endswith(" (s)"):
                    shown = (
                        "not limiting"
                        if value is not None and math.isinf(value)
                        else ("-" if value is None else f"<= {value * 1e6:.3g} us")
                    )
                    lines.append(f"- duration of {path[:-4]}: {shown}")
                else:
                    lines.append(f"- {path}: <= {fmt(value)}")
            lines.append("")
    if data_gaps:
        lines += ["## Data gaps (not evaluable)", "", *[f"- {g}" for g in data_gaps], ""]
    (out / "report.md").write_text("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_combination_search")
    parser.add_argument("--population", type=int, default=48)
    parser.add_argument("--generations", type=int, default=40)
    parser.add_argument("--workers", type=int, default=7)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--target-errors", type=int, default=300)
    parser.add_argument("--extra-hosts", type=str, default=None, help="JSON of database hosts")
    parser.add_argument("--verify", type=int, default=20, help="verify up to N Pareto designs")
    parser.add_argument("--singles", type=int, default=6, help="per-unknown requirements, top N")
    parser.add_argument("--skip-search", action="store_true", help="reuse evaluations.jsonl")
    parser.add_argument("--reuse-verified", action="store_true", help="reuse verified.json")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    settings = SearchSettings(target_errors=args.target_errors, extra_hosts_path=args.extra_hosts)
    lib = library_for(settings)

    start = time.perf_counter()
    if args.skip_search:
        rows = [json.loads(x) for x in (args.out / "evaluations.jsonl").read_text().splitlines()]
    else:
        rows = run_search(
            lib,
            settings,
            population=args.population,
            generations=args.generations,
            workers=args.workers,
            out=args.out,
            seed=args.seed,
            progress=lambda m: print(m, flush=True),
        )
    pareto = pareto_rows(rows)
    (args.out / "pareto.json").write_text(json.dumps(pareto, indent=1, default=str))
    print(f"Pareto set: {len(pareto)} combinations", flush=True)

    top = sorted(pareto, key=lambda r: -r["bound"])[: args.verify]
    if args.reuse_verified and (args.out / "verified.json").exists():
        verified = json.loads((args.out / "verified.json").read_text())
    else:
        verified = verify(top, 1000, 3, args.workers, args.extra_hosts) if top else []
    (args.out / "verified.json").write_text(json.dumps(verified, indent=1, default=str))

    leaders = [r for r in sorted(pareto, key=lambda r: -r["bound"]) if r["bound"] >= 1.0]
    summary_path = args.out / "summary.json"
    if args.reuse_verified and summary_path.exists():
        singles = json.loads(summary_path.read_text()).get("singles", {})
    else:
        jobs = [(r["combination"], args.extra_hosts) for r in leaders[: args.singles]]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            single = list(pool.map(_singles, jobs))
        singles = {r["label"]: s for r, s in zip(leaders, single, strict=False)}

    gaps = [
        f"{p.label}: g factor not in the cited sources"
        for k, p in lib.partners.items()
        if k not in evaluable_partners(lib)
    ]
    meta = {
        "evaluated": len(rows),
        "evaluable": sum(1 for r in rows if r.get("evaluable")),
        "walltime_min": (time.perf_counter() - start) / 60.0,
        "population": args.population,
        "generations": args.generations,
        "target_errors": args.target_errors,
    }
    summary = {"meta": meta, "classes": summarise(rows), "singles": singles, "data_gaps": gaps}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=1, default=str))
    write_report(args.out, rows, pareto, verified, singles, gaps, meta)
    print(f"wrote {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
