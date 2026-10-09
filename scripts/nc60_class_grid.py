#!/usr/bin/env python
"""Systematic grid over every N@C60 design class, complementing the NSGA-II search.

A class is design x data carrier x partner x initialisation route x readout route x
detuning option (``alphaqchip.strict.nc60``). Every class is evaluated on a grid of
cell pitch, partner distance and temperature (field 0.35 T, or the lowest grid field at
which the partner and the molecule stay detuned), bound only. The best point of each
class then gets its requirement. Writes results/nc60_class_grid/{grid.jsonl,
best.json, grid.md}.

    python scripts/nc60_class_grid.py --workers 5
    python scripts/nc60_class_grid.py --partners c_hbn c_hbn_13c --out results/nc60_frontier_grid
"""

from __future__ import annotations

import argparse
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from alphaqchip.strict.evaluate import evaluate_strict
from alphaqchip.strict.nc60 import Combination, CombinationError, build
from alphaqchip.strict.search import (
    NC60_DESIGNS,
    SearchSettings,
    evaluable_partners,
    library_for,
    result_row,
)

ROOT = Path(__file__).resolve().parents[1]
PITCHES = (1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 16.0, 25.0)
TEMPERATURES = (250.0, 300.0)
FIELDS = (0.35, 0.05, 1.0)


def distances(kind: str, lo: float, hi: float, layers: int) -> list[float]:
    if kind == "layers":
        return [float(k) for k in range(layers)]
    if kind == "depth":
        return [lo, lo + 2.0, lo + 6.0]
    return [lo, (lo + hi) / 2.0, hi]


def classes(lib: Any, only: list[str] | None = None) -> list[dict[str, Any]]:
    out = []
    for design in NC60_DESIGNS:
        if only and design == "molecule":
            continue
        partners = [None] if design == "molecule" else evaluable_partners(lib)
        if only:
            partners = [p for p in partners if p in only]
        for partner, data, detune in itertools.product(
            partners, ("nucleus", "electron"), ("hyperfine", "gradient")
        ):
            if partner is None:
                out.append(
                    {"design": design, "data": data, "coupler_detuning": detune, "partner": None}
                )
                continue
            p = lib.partners[partner]
            inits = p.init_routes() + (["thermal"] if design == "mol_proc" else [])
            reads = p.readout_routes() + (["direct"] if design == "mol_proc" else [])
            for init, read in itertools.product(inits, reads):
                if design == "mol_proc" and init == "thermal" and read == "direct":
                    continue
                out.append(
                    {
                        "design": design,
                        "data": data,
                        "coupler_detuning": detune,
                        "partner": partner,
                        "init": init,
                        "readout": read,
                    }
                )
    return out


def _bound(combo_json: dict[str, Any]) -> dict[str, Any]:
    settings = SearchSettings(target_errors=300)
    lib = library_for(settings)
    combo = Combination.model_validate(combo_json)
    try:
        cand = build(combo, lib)
    except CombinationError as exc:
        return {"combination": combo_json, "label": combo.label, "valid": False, "reason": str(exc)}
    result = evaluate_strict(cand, settings.strict(), requirement=False)
    return result_row(combo, result, 0.0, lib)


def _full(combo_json: dict[str, Any]) -> dict[str, Any]:
    settings = SearchSettings(target_errors=500)
    lib = library_for(settings)
    combo = Combination.model_validate(combo_json)
    result = evaluate_strict(build(combo, lib), settings.strict())
    return result_row(combo, result, 0.0, lib)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_class_grid")
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument(
        "--partners", nargs="*", default=None, help="only these partners (default: all classes)"
    )
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    lib = library_for(SearchSettings())
    jobs: dict[str, dict[str, Any]] = {}
    for cls in classes(lib, args.partners):
        geo = lib.partners[cls["partner"]].geometry if cls["partner"] else None
        dists = (
            [None] if geo is None else distances(geo.kind, geo.min_nm, geo.max_nm, geo.max_layers)
        )
        for pitch, dist, temp in itertools.product(PITCHES, dists, TEMPERATURES):
            chosen = None
            for field in FIELDS:  # the first field at which partner and molecule are detuned
                chosen = Combination(
                    pitch_nm=pitch,
                    partner_distance=dist,
                    temperature_K=temp,
                    field_T=field,
                    **{k: v for k, v in cls.items() if v is not None},
                )
                try:
                    build(chosen, lib)
                    break
                except CombinationError as exc:
                    if "secular" not in str(exc):
                        break  # invalid for another reason: recorded with that reason
            assert chosen is not None
            jobs[chosen.model_dump_json()] = chosen.model_dump(mode="json")
    print(f"{len(jobs)} grid points over {len(classes(lib, args.partners))} classes", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(_bound, jobs.values(), chunksize=4))
    with (args.out / "grid.jsonl").open("w") as fh:
        for row in rows:
            fh.write(json.dumps(row, default=str) + "\n")
    best: dict[str, dict[str, Any]] = {}
    for row in rows:
        if not row.get("evaluable"):
            continue
        c = row["combination"]
        key = " | ".join(
            str(c.get(k))
            for k in ("design", "data", "partner", "init", "readout", "coupler_detuning")
        )
        if key not in best or row["bound"] > best[key]["bound"]:
            best[key] = row
    leaders = sorted(best.values(), key=lambda r: -r["bound"])
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        full = list(pool.map(_full, [r["combination"] for r in leaders[:12]]))
    (args.out / "best.json").write_text(
        json.dumps({"best_per_class": leaders, "leaders": full}, indent=1, default=str)
    )
    lines = [
        "# Every design class on a grid (bound with every unknown at its optimistic limit)",
        "",
        f"{len(rows)} grid points, {sum(1 for r in rows if r.get('evaluable'))} evaluable, "
        f"{len(best)} classes with an evaluable point.",
        "",
        "| class (design, data, partner, init, readout, detuning) | best bound | at pitch (nm), "
        "partner dist., T (K), B (T) |",
        "|---|---|---|",
    ]
    for key, r in sorted(best.items(), key=lambda kv: -kv[1]["bound"]):
        c = r["combination"]
        lines.append(
            f"| {key} | {r['bound']:.3g} | {c['pitch_nm']:.3g}, {c.get('partner_distance')}, "
            f"{c['temperature_K']:.0f}, {c['field_T']:.3g} |"
        )
    lines += ["", "## Leading classes with requirement", ""]
    for r in full:
        req = r.get("requirement")
        lines.append(
            f"- {r['label']}: bound {r['bound']:.3g}, requirement "
            f"{'-' if req is None else f'{req:.3g}'} ({r['verdict']})"
        )
    (args.out / "grid.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
