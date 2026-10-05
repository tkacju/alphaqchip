#!/usr/bin/env python
"""Does the homogeneous-vs-heterogeneous verdict survive the role library's assumptions?

Runs the heterogeneous role search (``search=toy_heterogeneous``) once per scenario.
Each scenario changes one assumption for every design through ``FamilySpace.fixed``:
the interface selectivity margin S (baseline 10) or the depth of the near-surface SiC
and diamond defects (baseline 1 nm). For each scenario and target it reports which
classes the non-dominated set contains or, when nothing is feasible, each class's
design nearest to the QEC threshold. Writes the summaries as JSON. TOY physics.

    python scripts/heterogeneous_sensitivity.py --generations 20 \
        --out "$ALPHAQCHIP_RESULTS/sensitivity/heterogeneous.json"
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

from alphaqchip.config import load_config
from alphaqchip.reporting import architecture_class_summary
from alphaqchip.workflows.search import SearchRunner


def _depth(nm: float) -> dict[str, Any]:
    value = {"value": nm, "unit": "nm"}
    return {
        "platforms.sic.defect.depth_below_surface": value,
        "platforms.diamond.defect.depth_below_surface": value,
    }


SCENARIOS: dict[str, dict[str, Any]] = {
    "baseline (S=10, depth 1 nm)": {},
    "S=3": {"interface_selectivity": 3.0},
    "S=30": {"interface_selectivity": 30.0},
    "depth 0.5 nm": _depth(0.5),
    "depth 2 nm": _depth(2.0),
}


def run_scenario(cfg: Any, fixed: dict[str, Any], generations: int) -> dict[str, Any]:
    space = cfg.search.space
    families = [space.families[0].model_copy(update={"fixed": fixed}), *space.families[1:]]
    search = cfg.search.model_copy(
        update={
            "space": space.model_copy(update={"families": families}),
            "generations": generations,
        }
    )
    runner = SearchRunner(cfg.model_copy(update={"search": search}))
    start = time.perf_counter()
    outcome = runner.run()
    evaluations = [p.evaluation for p in outcome.points if p.evaluation is not None]
    targets = {t.value: search.target_objectives(t) for t in search.targets}
    summary = architecture_class_summary(evaluations, targets, search.feasibility_probability)
    return {
        "fixed": fixed,
        "classes": summary,
        "redrawn_proposals": sum(runner.rejected.values()),
        "evaluated_invalid": sum(p.candidate_id == "invalid" for p in outcome.points),
        "seconds": time.perf_counter() - start,
    }


def describe(result: dict[str, Any]) -> list[str]:
    classes = result["classes"]
    if classes is None:
        return ["  only one class evaluated"]
    d = classes["designs"]
    lines = [
        f"  designs {d['homogeneous']} homogeneous / {d['heterogeneous']} heterogeneous; "
        f"{result['redrawn_proposals']} proposals redrawn, {result['evaluated_invalid']} "
        f"evaluated invalid; {result['seconds']:.0f} s"
    ]
    for target, entry in classes["targets"].items():
        if "front" in entry:
            f = entry["front"]
            lines.append(
                f"  {target}: non-dominated {f['homogeneous']} homogeneous, "
                f"{f['heterogeneous']} heterogeneous"
            )
            continue
        parts = []
        for name in ("homogeneous", "heterogeneous"):
            near = entry["nearest"][name]
            if near["probability"] > 0:
                parts.append(f"{name} P={near['probability']:.2f}")
            else:
                ratio = near["p_eff_over_threshold"]
                parts.append(f"{name} {ratio:.2f}x threshold ({near['design']})")
        lines.append(f"  {target}: nothing feasible; nearest " + "; ".join(parts))
    return lines


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--generations", type=int, default=20)
    parser.add_argument("--out", default="results/sensitivity/heterogeneous.json")
    parser.add_argument("--only", nargs="*", help="scenario names to run (default: all)")
    args = parser.parse_args(argv)
    cfg, _ = load_config(["search=toy_heterogeneous"])
    results: dict[str, Any] = {}
    for name, fixed in SCENARIOS.items():
        if args.only and name not in args.only:
            continue
        results[name] = run_scenario(cfg, fixed, args.generations)
        print(name)
        print("\n".join(describe(results[name])), flush=True)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"generations": args.generations, "scenarios": results}, indent=2))
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
