#!/usr/bin/env python
"""Render the verification data as Markdown tables (step by step, per result).

Reads results/verification/{original_model.json,verification.json} (written by
scripts/verify_best_results.py with the original and the corrected pipeline) and writes
results/verification/tables.md, used verbatim in the verification document.

    python scripts/verification_tables.py
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "results" / "verification"


def fmt(x: Any, digits: int = 4) -> str:
    if x is None:
        return "–"
    if isinstance(x, (int, float)):
        if x == 0:
            return "0"
        if abs(x) >= 1e4 or abs(x) < 1e-3:
            return f"{x:.{digits - 1}e}"
        return f"{x:.{digits}g}"
    return str(x)


def steps_table(steps: list[dict[str, Any]]) -> list[str]:
    lines = [
        "| # | quantity | independent value | unit | how | pipeline | relative difference |",
        "|---|---|---|---|---|---|---|",
    ]
    for i, s in enumerate(steps, 1):
        lines.append(
            f"| {i} | {s['name']} | {fmt(s['value'], 6)} | {s['unit']} | {s['how']} | "
            f"{fmt(s['pipeline'], 6)} | {s['agreement']} |"
        )
    return lines


def scan_table(scan: list[dict[str, float]], d: tuple[int, int]) -> list[str]:
    lines = [
        f"| scale s | p_L(d={d[0]}) per round | p_L(d={d[1]}) per round | larger d better? |",
        "|---|---|---|---|",
    ]
    for row in scan:
        better = "yes" if row["pL5"] < row["pL3"] else "no"
        lines.append(f"| {row['s']:.3f} | {row['pL3']:.4g} | {row['pL5']:.4g} | {better} |")
    return lines


def main() -> int:
    original = json.loads((DIR / "original_model.json").read_text())
    corrected = json.loads((DIR / "verification.json").read_text())
    out: list[str] = []
    for name, orig in original.items():
        case = orig["case"]
        out += [f"## {name}: {case['title']}", ""]
        out += [
            "### Original model (as reported): step by step",
            "",
            *steps_table(orig["steps"]),
            "",
            "Circuit channels (Stim parameters), original model:",
            "",
            "| channel | pipeline | independent |",
            "|---|---|---|",
        ]
        for k, v in orig["pipeline_channels"].items():
            out.append(f"| {k} | {fmt(v, 6)} | {fmt(orig['independent_channels'][k], 6)} |")
        cal = orig["pipeline_calibration"]
        cross = cal.get("crossing")
        out += [
            "",
            f"Threshold scale, original model: fitted law **{fmt(cal.get('fit'))}** (reported); "
            f"pipeline d3/d5 crossing {fmt(None if not cross else cross[1])}; independent Stim "
            f"d3/d5 crossing {fmt(orig['stim_independent_crossing']['crossing'])}.",
            "",
        ]
        cor = corrected.get(name, {})
        if "invalid" in cor:
            out += [f"**Corrected model: not buildable.** {cor['invalid']}", ""]
            continue
        if not cor:
            continue
        tr = cor["trace"]
        out += [
            "### Corrected model: step by step",
            "",
            *steps_table(cor["steps"]),
            "",
            "Circuit channels, corrected model (idle with its Pauli split):",
            "",
            "| channel | pipeline | independent |",
            "|---|---|---|",
        ]
        for k, v in cor["pipeline_channels"].items():
            out.append(f"| {k} | {fmt(v, 6)} | {fmt(cor['independent_channels'][k], 6)} |")
        ccal = tr["calibration"]
        bases = ccal.get("bases") or {}
        out += [
            "",
            "Idle Pauli fractions (x, y, z): "
            + ", ".join(fmt(v) for v in ccal.get("idle_pauli") or []),
            "",
            "| memory basis | fitted threshold scale | d3/d5 crossing (pipeline) |",
            "|---|---|---|",
        ]
        for b, v in bases.items():
            cr = v.get("crossing_scales")
            fit_b, cross_b = fmt(v.get("threshold_scale")), fmt(None if not cr else cr[1])
            out.append(f"| {b} | {fit_b} | {cross_b} |")
        out += [
            "",
            f"Corrected threshold scale (fitted law, worst basis {ccal.get('limiting_basis')}): "
            f"**{fmt(tr['bound'])}**; requirement on every unknown error "
            f"{fmt(tr['requirement'])}.",
            "",
            "Independent Stim crossings, corrected channels:",
            "",
            "| basis | d pair | crossing scale |",
            "|---|---|---|",
        ]
        for key, v in cor["stim_corrected"].items():
            out.append(f"| {key[0]} | {key[1]}/{key[2]} | {fmt(v['crossing'])} |")
        out += ["", "Independent Stim scan, X basis, d = 5 and 7 (corrected channels):", ""]
        out += scan_table(cor["stim_corrected"]["x57"]["scan"], (5, 7))
        out.append("")
    text = "\n".join(out) + "\n"
    text = text.replace(
        "must be >= 10 (not checked by the builder)",
        "must be >= 10 (the builder checked only the qubit line before this verification)",
    )
    (DIR / "tables.md").write_text(text)
    print(f"wrote {DIR / 'tables.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
