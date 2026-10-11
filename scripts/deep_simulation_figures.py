#!/usr/bin/env python
"""Figures of the deep simulation of R4 (results/deep_simulation/*.png).

python scripts/deep_simulation_figures.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "deep_simulation"
BUDGET = 0.0023823004324442505


def gate_errors() -> None:
    dev = json.loads((OUT / "device.json").read_text())
    rows = dev["I"]["rows"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, gate in zip(axes, ("X/2", "X"), strict=True):
        for enc, style in (("inner", "o-"), ("outer", "s--")):
            zs = sorted({r["zfs_MHz"] for r in rows})
            best_n = [
                min(
                    r["error_with_neighbours"]
                    for r in rows
                    if r["encoding"] == enc and r["gate"] == gate and r["zfs_MHz"] == z
                )
                for z in zs
            ]
            best_i = [
                min(
                    r["error_isolated"]
                    for r in rows
                    if r["encoding"] == enc and r["gate"] == gate and r["zfs_MHz"] == z
                )
                for z in zs
            ]
            ax.loglog(zs, best_n, style, label=f"{enc}, with neighbour couplings")
            ax.loglog(
                zs, [max(v, 1e-9) for v in best_i], style, alpha=0.35, label=f"{enc}, isolated"
            )
        ax.axhline(BUDGET, color="k", lw=0.8, ls=":")
        ax.text(11, BUDGET * 1.2, "budget 0.24 %", fontsize=8)
        ax.axvspan(1, 15, color="tab:green", alpha=0.12, label="measured static ZFS, <= ~15 MHz")
        ax.set_xlim(9, 1100)
        ax.set_xlabel("static axial splitting D' (MHz)")
        ax.set_title(f"{gate} gate on the S = 3/2 molecule (best pulse; floor 1e-9)", fontsize=10)
    axes[0].set_ylabel("1 - average gate fidelity")
    axes[0].legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(OUT / "gate_error_vs_zfs.png", dpi=150)


def logical() -> None:
    q3 = json.loads((OUT / "qec3.json").read_text())
    fig, ax = plt.subplots(figsize=(7, 4.5))
    picks = [
        ("strict bound", "CSS", "independent", "strict model, CSS"),
        ("strict bound", "XZZX", "independent", "strict model, XZZX"),
        ("strict bound", "XZZX", "correlated", "+ correlated flips, XZZX"),
        ("S=3/2 f1=0.0 outer", "XZZX", "independent", "S = 3/2 statistics, XZZX"),
        ("S=3/2 f1=0.0 outer", "XZZX", "correlated", "S = 3/2 + correlated, XZZX"),
        ("S=3/2 f1=0.0 outer", "CSS", "correlated", "S = 3/2 + correlated, CSS"),
    ]
    for noise, code, mode, label in picks:
        rows = [
            r for r in q3["rows"] if r["noise"] == noise and r["code"] == code and r["mode"] == mode
        ]
        # the limiting (worse) memory basis at each distance
        ds = sorted(int(k) for k in rows[0]["p_round"])
        worst = [max(r["p_round"][str(d)] for r in rows) for d in ds]
        ax.semilogy(ds, worst, "o-", label=label)
    ax.set_xlabel("code distance d")
    ax.set_ylabel("logical error per round (worse basis)")
    ax.set_title("R4 logical qubit at its own noise (gates as in the strict bound)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(OUT / "logical_vs_distance.png", dpi=150)


def main() -> int:
    gate_errors()
    logical()
    print(f"wrote {OUT / 'gate_error_vs_zfs.png'} and {OUT / 'logical_vs_distance.png'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
