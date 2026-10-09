#!/usr/bin/env python
"""What would bring the best data-backed N@C60 combinations to threshold?

For the leading combinations of the strict search that use only measured detuning
(results/nc60_combination_search/pareto.json and evaluations.jsonl), one library value at a
time is replaced by a target value and the strict bound recomputed:

* a faster N@C60 microwave drive (shorter pi pulses inside every swap and gate);
* a longer partner coherence (T1, T2);
* a longer N@C60 electron T2 (host).

Every replaced value carries SourceType.REQUIREMENT ("what-if"), so the strict audit
reports it as a stand-in, never as data. Writes results/nc60_what_if/{what_if.json,
what_if.md}.

    python scripts/nc60_what_if.py --designs 3
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from alphaqchip.core.enums import SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance
from alphaqchip.strict.nc60 import Combination, Library, build, load_library
from alphaqchip.strict.search import SearchSettings, result_row

ROOT = Path(__file__).resolve().parents[1]


def target(value: float, unit: str, what: str) -> Estimate:
    prov = Provenance(source_type=SourceType.REQUIREMENT, notes=f"what-if target: {what}")
    return Estimate.exact(value, unit, prov)


def scale_drive(factor: float) -> Callable[[Library], Library]:
    def apply(lib: Library) -> Library:
        mol = lib.molecule
        rabi = mol.electron_rabi.magnitude("MHz") * factor
        update = {
            "electron_rabi": target(rabi, "MHz", f"N@C60 microwave Rabi x{factor:g}"),
            "selective_pulse_duration": target(
                mol.selective_pulse_duration.magnitude("ns") / factor,
                "ns",
                f"selective pulse x1/{factor:g}",
            ),
        }
        return lib.model_copy(update={"molecule": mol.model_copy(update=update)})

    return apply


def scale_partner_coherence(partner: str, factor: float) -> Callable[[Library], Library]:
    def apply(lib: Library) -> Library:
        p = lib.partners[partner]
        update: dict[str, Any] = {}
        for name in ("T1", "T2_hahn", "T2_DD"):
            est = getattr(p, name)
            if est is not None:
                update[name] = target(
                    est.magnitude("us") * factor, "us", f"{partner} {name} x{factor:g}"
                )
        partners = {**lib.partners, partner: p.model_copy(update=update)}
        return lib.model_copy(update={"partners": partners})

    return apply


def scale_molecule_t2(factor: float) -> Callable[[Library], Library]:
    def apply(lib: Library) -> Library:
        host = lib.hosts["c60_crystal"]
        t2 = target(host.T2_hahn.magnitude("us") * factor, "us", f"N@C60 T2 x{factor:g}")
        hosts = {**lib.hosts, "c60_crystal": host.model_copy(update={"T2_hahn": t2})}
        return lib.model_copy(update={"hosts": hosts})

    return apply


def scenarios(partner: str | None) -> dict[str, Callable[[Library], Library]]:
    out: dict[str, Callable[[Library], Library]] = {"as measured": lambda lib: lib}
    for f in (2.0, 4.0):
        out[f"N@C60 drive x{f:g}"] = scale_drive(f)
    if partner is not None:
        for f in (3.0, 10.0):
            out[f"{partner} coherence x{f:g}"] = scale_partner_coherence(partner, f)
    out["N@C60 T2 x2"] = scale_molecule_t2(2.0)
    return out


def _run(args: tuple[dict[str, Any], str, str | None]) -> dict[str, Any]:
    from alphaqchip.strict.evaluate import evaluate_strict

    combo_json, name, partner = args
    settings = SearchSettings(target_errors=500)
    lib = scenarios(partner)[name](load_library())
    combo = Combination.model_validate(combo_json)
    try:
        cand = build(combo, lib)
    except ValueError as exc:
        return {"scenario": name, "label": combo.label, "valid": False, "reason": str(exc)}
    result = evaluate_strict(cand, settings.strict())
    row = result_row(combo, result, 0.0, lib)
    return {"scenario": name, **row}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--search", type=Path, default=ROOT / "results" / "nc60_combination_search")
    parser.add_argument("--grid", type=Path, default=ROOT / "results" / "nc60_class_grid")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_what_if")
    parser.add_argument("--designs", type=int, default=3)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    rows = [json.loads(x) for x in (args.search / "evaluations.jsonl").read_text().splitlines()]
    grid = args.grid / "grid.jsonl"
    if grid.exists():
        rows += [json.loads(x) for x in grid.read_text().splitlines()]
    measured = [
        r
        for r in rows
        if r.get("evaluable") and r["combination"].get("coupler_detuning") == "hyperfine"
    ]
    best: dict[tuple[Any, ...], dict[str, Any]] = {}
    for r in measured:
        c = r["combination"]
        cls = (c["design"], c.get("partner"), c["data"], c["init"], c["readout"])
        if cls not in best or r["bound"] > best[cls]["bound"]:
            best[cls] = r
    leaders = sorted(best.values(), key=lambda r: -r["bound"])[: args.designs]
    jobs = [
        (r["combination"], name, r["combination"].get("partner"))
        for r in leaders
        for name in scenarios(r["combination"].get("partner"))
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        out = list(pool.map(_run, jobs))
    (args.out / "what_if.json").write_text(json.dumps(out, indent=1, default=str))
    lines = [
        "# What-if: one improvement at a time (data-backed detuning only)",
        "",
        "| combination | change (a requirement, not data) | bound | requirement | verdict |",
        "|---|---|---|---|---|",
    ]
    for r in out:
        bound, req = r.get("bound"), r.get("requirement")
        lines.append(
            f"| {r['label']} | {r['scenario']} | {'-' if bound is None else f'{bound:.3g}'} | "
            f"{'-' if req is None else f'{req:.3g}'} | {r.get('verdict', r.get('reason', ''))} |"
        )
    (args.out / "what_if.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
