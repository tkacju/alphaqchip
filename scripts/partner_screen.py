#!/usr/bin/env python
"""Screen the room-temperature partner database against the N@C60 partner spec.

Loads configs/strict/partner_candidates.yaml, checks every candidate against C1-C5
(alphaqchip.strict.partner_screen), ranks them, and adds the nuclear-bath-limited T2 of
each host computed from its crystal structure with the Kanai et al. (2022) scaling law
(alphaqchip.spin.bath_scaling) where the isotope table covers its elements. Writes
results/partner_screen/{screen.json,screen.md}.

    python scripts/partner_screen.py
    python scripts/partner_screen.py --offline   # skip the Materials Project structures
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from alphaqchip.spin.bath_scaling import KANAI_REFERENCE, bath_t2, element_densities
from alphaqchip.strict.partner_screen import (
    SPEC_SOURCE,
    Spec,
    load_candidates,
    rank_key,
    screen,
    summary,
)

ROOT = Path(__file__).resolve().parents[1]
#: crystal structures behind the bath estimate: a local file or a Materials Project entry
HOST_STRUCTURES: dict[str, str] = {
    "diamond": "data/examples/structures/diamond_cod-9008564.json",
    "4H-SiC": "mp-11714",
    "hBN": "mp-604884",
    "C60 crystal (N@C60 host)": "data/examples/structures/c60_mp-667273.json",
    "ZnO (context)": "mp-2133",
}


def host_bath(offline: bool) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    client = None
    for host, source in HOST_STRUCTURES.items():
        try:
            if source.endswith(".json"):
                data = json.loads((ROOT / source).read_text())
                cell, symbols = data["cell"], data["symbols"]
            elif offline:
                continue
            else:
                from alphaqchip.databases.optimade import OptimadeClient

                client = client or OptimadeClient("mp")
                structure, _ = client.structure(source)
                cell, symbols = structure.lattice_vectors, structure.site_symbols
            result = bath_t2(element_densities(cell, symbols))
        except Exception as exc:  # network or missing isotope data: reported, not guessed
            out[host] = {"source": source, "error": f"{type(exc).__name__}: {exc}"[:200]}
            continue
        out[host] = {
            "source": source,
            "T2_ms": result.t2_s * 1e3,
            "limiting": result.limiting,
            "dilute": result.dilute,
        }
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "partner_screen")
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)

    spec = Spec()
    candidates = load_candidates()
    rows: list[dict[str, Any]] = []
    for key, cand in candidates.items():
        checks = screen(cand, spec)
        rows.append({"key": key, "candidate": cand, "checks": checks})
    rows.sort(key=lambda r: rank_key(r["checks"]))
    bath = host_bath(args.offline)

    payload = {
        "spec": spec.__dict__,
        "spec_source": SPEC_SOURCE,
        "bath_reference": KANAI_REFERENCE,
        "host_bath": bath,
        "candidates": [
            {
                "key": r["key"],
                "label": r["candidate"].label,
                "family": r["candidate"].family,
                "evidence": r["candidate"].evidence,
                "summary": summary(r["checks"]),
                "checks": [c.__dict__ for c in r["checks"]],
            }
            for r in rows
        ],
    }
    (args.out / "screen.json").write_text(json.dumps(payload, indent=1, default=str))

    mark = {"pass": "✓", "fail": "✗", "unknown": "?", "n/a": "–"}
    lines = [
        "# Partner screen: room-temperature spin systems against the N@C60 partner spec",
        "",
        f"Spec ({SPEC_SOURCE}):",
        f"C1 T1 ≥ {spec.t1_min_s * 1e6:g} µs ({spec.t1_min_gradient_s * 1e6:g} µs with a "
        f"gradient); C2 Hahn T2 ≥ {spec.t2_min_s * 1e6:g} µs ({spec.t2_min_gradient_s * 1e6:g} "
        f"µs); C3 initialisation ≤ {spec.init_error_max:.0%} in ≤ "
        f"{spec.init_time_max_s * 1e6:g} µs; C4 within {spec.distance_max_nm:g} nm with "
        f"coherence; C5 detuning ≥ {spec.selectivity:g} J (at {spec.field_T:g} T).",
        "✓ pass, ✗ fail (factor = how far from the target), ? not reported, – does not apply.",
        "",
        "| rank | candidate | evidence | C1 T1 | C2 T2 | C3 init | C4 placement | C5 detuning |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for i, r in enumerate(rows, 1):
        cells = []
        for c in r["checks"]:
            factor = "" if c.factor is None or c.status == "pass" else f" ×{c.factor:.2g}"
            cells.append(f"{mark[c.status]}{factor} {c.note}")
        cand = r["candidate"]
        lines.append(f"| {i} | {cand.label} | {cand.evidence} | " + " | ".join(cells) + " |")
    lines += [
        "",
        f"## Nuclear-bath limit of the hosts ({KANAI_REFERENCE})",
        "",
        "| host | structure | bath-limited T2 | limiting isotope | within the fit's range |",
        "|---|---|---|---|---|",
    ]
    for host, b in bath.items():
        if "error" in b:
            lines.append(f"| {host} | {b['source']} | – ({b['error']}) | | |")
        else:
            lines.append(
                f"| {host} | {b['source']} | {b['T2_ms']:.3g} ms | {b['limiting']} | "
                f"{'yes' if b['dilute'] else 'no (dense bath: an overestimate)'} |"
            )
    (args.out / "screen.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
