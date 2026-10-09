#!/usr/bin/env python
"""The leading N@C60 combinations in every database host with a computed nuclear bath.

Inputs: the host screen (scripts/nc60_host_screen.py --cce N:
results/nc60_host_screen/screened.json) and the combination search
(scripts/nc60_combination_search.py: results/nc60_combination_search/pareto.json).

Each screened host with a CCE result becomes a real-data host entry:
- cage spacing from its database structure (derived);
- nuclear-bath limit of the electron T2 (CCE, simulation);
- electron T2 = (1/T2(CS2, measured) + 1/T2(bath))^-1 (derived);
- T1 and the Orbach gap transferred from crystalline C60 and CS2 (the T1 of N@C60 has
  been measured in no other solid host), and listed as transferred.

The leading combinations are then re-evaluated in every host (pitch raised to the host's
cage spacing where needed). Writes results/nc60_host_screen/strict_hosts.json (for
--extra-hosts of the search) and results/nc60_host_sweep/{sweep.json,sweep.md}.

    python scripts/nc60_host_sweep.py --designs 6
"""

from __future__ import annotations

import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import yaml

from alphaqchip.strict.nc60 import LIBRARY_PATH, Combination
from alphaqchip.strict.search import SearchSettings, evaluate_combination

ROOT = Path(__file__).resolve().parents[1]
TRANSFER_T1 = (
    "crystalline C60 (Toth 2008): the T1 of N@C60 has been measured in no other solid host"
)


def host_entries(screened: list[dict[str, Any]]) -> dict[str, Any]:
    base = yaml.safe_load(LIBRARY_PATH.read_text())["hosts"]["c60_crystal"]
    entries: dict[str, Any] = {}
    for row in screened:
        cce = row.get("cce") or {}
        t2_ms = cce.get("T2_bath_ms")
        if t2_ms is None or not math.isfinite(t2_ms) or row["cage_spacing_angstrom"] is None:
            continue
        provider, entry = row["provider"], row["entry_id"]
        key = f"{provider}_{entry}"
        record = {k: row["meta"].get(k) for k in ("url", "retrieved", "doi", "title", "celltemp")}
        db = "Crystallography Open Database" if provider == "cod" else "Materials Project"
        entries[key] = {
            "label": f"{row['formula']} ({db} {entry})",
            "reference_temperature": base["reference_temperature"],
            "T1": {
                **base["T1"],
                "conditions": {"transferred_from": TRANSFER_T1},
            },
            "T2_hahn": base["T2_hahn"],
            "orbach_gap": base["orbach_gap"],
            "cage_spacing": {
                "value": row["cage_spacing_angstrom"] / 10.0,
                "unit": "nm",
                "exact": True,
                "source": "derived",
                "reference": f"{db} {entry} ({record['url']}), nearest C60 centre distance "
                "(alphaqchip.databases.fullerene_hosts)",
            },
            "T2_bath_limit": {
                "value": t2_ms,
                "unit": "ms",
                "exact": True,
                "source": "simulation",
                "reference": f"CCE-2 (PyCCE 1.1.1) on {db} {entry}: N at a cage centre, "
                "natural isotopes, 0.35 T (scripts/nc60_host_screen.py)",
            },
            "combine_bath": True,
            "source": record,
        }
    return entries


def _evaluate(args: tuple[dict[str, Any], str]) -> dict[str, Any]:
    combo_json, extra = args
    return evaluate_combination(combo_json, SearchSettings(extra_hosts_path=extra))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--screen", type=Path, default=ROOT / "results" / "nc60_host_screen")
    parser.add_argument("--search", type=Path, default=ROOT / "results" / "nc60_combination_search")
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "nc60_host_sweep")
    parser.add_argument("--designs", type=int, default=6)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    screened = json.loads((args.screen / "screened.json").read_text())
    hosts = host_entries(screened)
    extra = args.screen / "strict_hosts.json"
    extra.write_text(json.dumps(hosts, indent=1))
    print(f"{len(hosts)} database hosts with a computed bath -> {extra}")

    pareto = json.loads((args.search / "pareto.json").read_text())
    leaders = sorted(pareto, key=lambda r: -r["bound"])
    seen, designs = set(), []
    for r in leaders:  # one per design class
        c = r["combination"]
        cls = (c["design"], c.get("partner"), c["data"], c["coupler_detuning"])
        if cls not in seen:
            seen.add(cls)
            designs.append(c)
    designs = designs[: args.designs]
    jobs = []
    for c in designs:
        for key, host in {"c60_crystal": None, **hosts}.items():
            spacing = 1.008 if host is None else host["cage_spacing"]["value"]
            combo = {**c, "host": key, "pitch_nm": max(c["pitch_nm"], spacing)}
            jobs.append((Combination.model_validate(combo).model_dump(mode="json"), str(extra)))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(_evaluate, jobs))
    (args.out / "sweep.json").write_text(json.dumps(rows, indent=1, default=str))

    lines = [
        "# Leading combinations in every database host",
        "",
        "| design | host | cage spacing (nm) | bound | requirement | verdict |",
        "|---|---|---|---|---|---|",
    ]
    for (combo_json, _), row in zip(jobs, rows, strict=True):
        host = combo_json["host"]
        label = row.get("label", "").rsplit(" | ", 3)[0]
        spacing = 1.008 if host == "c60_crystal" else hosts[host]["cage_spacing"]["value"]
        bound = row.get("bound")
        req = row.get("requirement")
        lines.append(
            f"| {label} | {host} | {spacing:.3f} | "
            f"{'-' if bound is None else f'{bound:.3g}'} | "
            f"{'-' if req is None else f'{req:.3g}'} | "
            f"{row.get('verdict', row.get('reason', ''))} |"
        )
    (args.out / "sweep.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
