#!/usr/bin/env python
"""Reference designs for the N@C60 search: each partner spin alone, without N@C60.

Every evaluable partner (NV-, V_Si-, V_B-) is evaluated by the strict evaluation on a
grid: all its measured or 'native' (unmeasured) initialisation and readout routes,
pitch 2-30 nm, both detuning options of neighbouring identical spins, 250 and 300 K,
0.35 T. Shows whether adding N@C60 to a partner beats the partner on its own.
Writes results/nc60_references/{references.json,references.md}.

    python scripts/nc60_references.py
"""

from __future__ import annotations

import argparse
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from alphaqchip.strict.nc60 import Combination, CombinationError, normalise
from alphaqchip.strict.search import (
    SearchSettings,
    evaluable_partners,
    evaluate_combination,
    library_for,
)

ROOT = Path(__file__).resolve().parents[1]
PITCHES = (2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 30.0)


def _run(combo_json: dict[str, Any]) -> dict[str, Any]:
    return evaluate_combination(combo_json, SearchSettings(target_errors=300))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_references")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    lib = library_for(SearchSettings())
    jobs = []
    for name in evaluable_partners(lib):
        p = lib.partners[name]
        for init, read, pitch, detune, temp in itertools.product(
            p.init_routes(), p.readout_routes(), PITCHES, ("hyperfine", "gradient"), (250.0, 300.0)
        ):
            combo = Combination(
                design="partner",
                partner=name,
                init=init,
                readout=read,
                pitch_nm=pitch,
                field_T=0.35,
                temperature_K=temp,
                coupler_detuning=detune,
            )
            try:
                jobs.append(normalise(combo, lib).model_dump(mode="json"))
            except CombinationError:
                continue
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(_run, jobs))
    (args.out / "references.json").write_text(json.dumps(rows, indent=1, default=str))
    best: dict[tuple[str, str], dict[str, Any]] = {}
    for r in rows:
        if not r.get("evaluable"):
            continue
        c = r["combination"]
        key = (c["partner"], c["coupler_detuning"])
        if key not in best or r["bound"] > best[key]["bound"]:
            best[key] = r
    lines = [
        "# Reference: each partner alone (no N@C60)",
        "",
        f"{len(rows)} grid points. Best per partner and detuning option:",
        "",
        "| partner | detuning | routes | pitch (nm) | T (K) | bound | requirement | coverage | "
        "unknowns |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for (partner, detune), r in sorted(best.items()):
        c = r["combination"]
        req = r.get("requirement")
        lines.append(
            f"| {partner} | {detune} | init {c['init']}, read {c['readout']} | "
            f"{c['pitch_nm']:.3g} | {c['temperature_K']:.0f} | {r['bound']:.3g} | "
            f"{'-' if req is None else f'{req:.3g}'} | {r['coverage_fraction']:.2f} | "
            f"{r['unknowns']} |"
        )
    invalid = sorted({r.get("reason", "")[:90] for r in rows if not r.get("valid", True)})
    if invalid:
        lines += ["", "Invalid grid points (reasons):", "", *[f"- {x}" for x in invalid]]
    (args.out / "references.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
