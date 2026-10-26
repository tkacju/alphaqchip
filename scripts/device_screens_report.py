#!/usr/bin/env python
"""Device-level screens of the best strict N@C60 results (R1-R5) and of what-if variants of
R4, with full requirement scans and the device-level QEC.

Writes results/device_screens/{report.json, tables.md}.

    python scripts/device_screens_report.py
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "results" / "device_screens"

WHAT_IFS: dict[str, dict[str, Any]] = {
    "R4-W1": {
        "base": "R4",
        "title": "R4 + static splitting 14.8 MHz "
        "(measured in the buckycatcher complex: another host)",
        "static_zfs_MHz": 14.8,
    },
    "R4-W2": {
        "base": "R4",
        "title": "R4 + static splitting 14.8 MHz + 50 MHz Rabi frequency",
        "static_zfs_MHz": 14.8,
        "rabi_MHz": 50.0,
    },
    "R4-W3": {
        "base": "R4",
        "title": "R4 + static splitting 1 GHz + 50 MHz Rabi frequency (hypothetical)",
        "static_zfs_MHz": 1000.0,
        "rabi_MHz": 50.0,
    },
}


def _variant(lib: Any, spec: dict[str, Any]) -> Any:
    from alphaqchip.core.estimate import Estimate
    from alphaqchip.core.provenance import Provenance

    mol = lib.molecule
    update: dict[str, Any] = {}
    if "static_zfs_MHz" in spec:
        zfs = Estimate.exact(
            spec["static_zfs_MHz"], "MHz", Provenance.design(f"what-if: {spec['title']}")
        )
        update["electron"] = mol.electron.model_copy(update={"static_zfs": zfs})
    if "rabi_MHz" in spec:
        update["electron_rabi"] = Estimate.exact(
            spec["rabi_MHz"], "MHz", Provenance.design(f"what-if: {spec['title']}")
        )
    return lib.model_copy(update={"molecule": mol.model_copy(update=update)})


def screen_case(name: str) -> dict[str, Any]:
    from verify_best_results import CASES, library_and_combo

    from alphaqchip.strict.device_screens import ScreenSettings, nc60_hook
    from alphaqchip.strict.evaluate import evaluate_strict
    from alphaqchip.strict.nc60 import CombinationError, build
    from alphaqchip.strict.search import SearchSettings

    spec = WHAT_IFS.get(name)
    case = CASES[spec["base"] if spec else name]
    lib, combo = library_and_combo(case)
    if spec:
        lib = _variant(lib, spec)
    title = spec["title"] if spec else case["title"]
    start = time.time()
    try:
        cand = build(combo, lib)
    except CombinationError as exc:
        return {"name": name, "title": title, "invalid": str(exc)}
    strict = SearchSettings(target_errors=500).strict()
    hook = nc60_hook(combo, lib, ScreenSettings(detail="full", qec="always"), strict.physics)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        result = evaluate_strict(cand, strict, device=hook)
    assert result.device is not None
    return {
        "name": name,
        "title": title,
        "bound": result.bound,
        "requirement": result.requirement,
        "verdict": result.verdict,
        "candidate_status": result.candidate_status,
        "device": result.device.to_dict(),
        "walltime_s": time.time() - start,
    }


def tables(rows: list[dict[str, Any]]) -> str:
    def e(x: Any) -> str:
        if x is None:
            return "-"
        x = float(x)
        return f"{x:.3g}" if abs(x) >= 0.01 else f"{x:.2e}"

    md = ["# Device-level screens: best strict results and R4 what-ifs\n"]
    head = (
        "| case | bound | budget | level structure | crowding | frequency plan | device QEC "
        "| status |"
    )
    md += [head, "|" + "---|" * 8]
    for r in rows:
        if "invalid" in r:
            md.append(f"| {r['name']} | not buildable | | | | | | {r['invalid'][:60]} |")
            continue
        res = {x["name"]: x for x in r["device"]["results"]}

        def cell(name: str, res: dict[str, Any] = res) -> str:
            x = res[name]
            return f"{x['status']} ({e(x['value'])})" if x["value"] is not None else x["status"]

        md.append(
            f"| {r['name']} | {e(r['bound'])} | {e(r['device']['budget'])} | "
            f"{cell('level structure')} | {cell('spectral crowding')} | "
            f"{cell('frequency plan')} | {cell('device QEC')} | {r['candidate_status']} |"
        )
    md.append(
        "\nValues: gate-set error (level structure, crowding), error per molecule per round "
        "(frequency plan), threshold scale with the device-level idle (device QEC).\n"
    )
    for r in rows:
        md.append(f"## {r['name']}: {r['title']}\n")
        if "invalid" in r:
            md.append(f"Not buildable: {r['invalid']}\n")
            continue
        md.append(f"Strict verdict: {r['verdict']}. Device verdict: {r['device']['verdict']}\n")
        for x in r["device"]["results"]:
            md.append(f"- **{x['name']}** ({x['status']}): {x['summary']}")
            if x["requirement"]:
                md.append(f"  - requirement: {x['requirement']}")
        ch = r["device"]["device_channels"]
        if ch:
            md.append(
                f"- device idle {e(ch.get('idle'))} per round (strict {e(ch.get('strict_idle'))}): "
                f"{ch.get('own_statistics')}, leak {e(ch.get('leak_per_round'))}, neighbour flips "
                f"{e(ch.get('neighbour_flips'))}, partner flips {e(ch.get('partner_flips'))}"
            )
        md.append("")
    return "\n".join(md)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cases", nargs="*", default=["R1", "R2", "R3", "R4", "R5", *WHAT_IFS])
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(screen_case, args.cases))
    for r in rows:
        status = r.get("candidate_status", "not buildable")
        print(f"{r['name']}: bound {r.get('bound')}, {status}", flush=True)
    (OUT / "report.json").write_text(json.dumps(rows, indent=1, default=str))
    (OUT / "tables.md").write_text(tables(rows))
    print(f"wrote {OUT / 'report.json'} and {OUT / 'tables.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
