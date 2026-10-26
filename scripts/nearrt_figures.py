#!/usr/bin/env python
"""Figures for the near-room-temperature design study (2026-10-19).

    PYTHONPATH=src python scripts/nearrt_figures.py docs/near_rt/figures
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = Path("results/near_rt")
SLOT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.8,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "figure.facecolor": "white", "axes.facecolor": "white", "legend.frameon": False,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
})


def fig_ladder(out: Path) -> None:
    d = json.loads((RES / "ladder.json").read_text())
    rows = d["rows"]
    t = np.array([r["T_K"] for r in rows])
    fig, axs = plt.subplots(1, 2, figsize=(11.0, 4.3), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axs[0]
    ax.plot(t, [r["A_sil"] for r in rows], color=SLOT[1], label="molecular electron qubits "
            "read through an NV (incl. the island)")
    cells = d["nv_cells_optimised"]
    styles = [("DD gates (k=12), 1 T, SIL", SLOT[0], "-", "NV cells, today's DD gates, 1 T"),
              ("optimal control (k=2), 3 T, SIL", SLOT[2], "-",
               "NV cells, optimal-control gates, 3 T"),
              ("optimal control (k=2), 3 T, 3 photons/shot", SLOT[6], "--",
               "  + 10x brighter NV readout")]
    for key, col, ls, lab in styles:
        c = cells[key]["curve"]
        ax.plot([x["T_K"] for x in c], [x["error"] for x in c], color=col, ls=ls, label=lab)
    ax.axhline(0.0082, color=INK2, lw=1.0, ls=":")
    ax.text(4.3, 0.0095, "cell threshold 0.82 % (noisy-network surface code)", fontsize=7,
            color=INK2)
    ax.axhline(0.01, color=MUTED, lw=0.8, ls="--")
    for tk, lab in ((4.2, "4 K\ncryocooler"), (77, "77 K\nliquid N2"), (150, "150 K\nStirling"),
                    (250, "250 K\nPeltier")):
        ax.axvline(tk, color=GRID, lw=1.2, zorder=0)
        ax.text(tk * 1.03, 2.2e-5, lab, fontsize=6.8, color=INK2, va="bottom")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(4, 300)
    ax.set_ylim(1.5e-5, 1.2)
    ax.set_xlabel("operating temperature (K)")
    ax.set_ylabel("error of the binding operation per QEC round")
    ax.set_title("A. Where each architecture stops working", loc="left")
    ax.legend(loc="upper left", fontsize=7)
    # B: molecular links
    ax = axs[1]
    links = d["molecular_links"]
    lstyle = [("100 nm, 3 nm spacing, deuterated (T2 bath 2 ms)", SLOT[0], "100 nm link"),
              ("50 nm, 3 nm spacing, deuterated", SLOT[2], "50 nm link"),
              ("100 nm, 3 nm spacing, protonated (16.7 us)", SLOT[7],
               "100 nm link, protonated matrix")]
    for key, col, lab in lstyle:
        c = links[key]["curve"]
        ax.plot([x["T_K"] for x in c], [x["error"] for x in c], color=col, label=lab)
    ax.axhline(0.10, color=INK2, lw=1.0, ls=":")
    ax.text(4.3, 0.115, "link tolerance ~10 % (purified network)", fontsize=7, color=INK2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(4, 300)
    ax.set_ylim(1e-3, 1.2)
    ax.set_xlabel("operating temperature (K)")
    ax.set_ylabel("error of one N@C60-chain link")
    ax.set_title("B. N@C60 chains as wiring between cells", loc="left")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "fig1_temperature_ladder.png", dpi=220)
    plt.close(fig)


def fig_island_v2(out: Path) -> None:
    echo = json.loads(Path("results/real_physics/island_swap/echo_swap.json").read_text())
    scan = json.loads(Path("results/real_physics/island_swap/scan_rwa_B0_0.15.json").read_text())
    fig, ax = plt.subplots(figsize=(6.8, 3.9))
    def series(rows, iso, pol, key):
        rr = sorted([r for r in rows if r["isotope"] == iso and r["polarization"] == pol],
                    key=lambda r: r["B1_mT"])
        return [r["B1_mT"] for r in rr], [r[key] for r in rr]
    x, y = series(scan["rows"], "15N", "circular", "error_markov_T2_plus_quasistatic")
    ax.plot(x, y, "-o", color=SLOT[0], ms=4, mec="white", label="15N, circular rf, plain swap")
    x, y = series(echo, "15N", "circular", "error")
    ax.plot(x, y, "-D", color=SLOT[2], ms=5, mec="white", label="15N, circular rf, echo swap")
    x, y = series(echo, "15N", "linear", "error")
    ax.plot(x, y, "-s", color=SLOT[3], ms=4.5, mec="white", label="15N, linear rf, echo swap")
    x, y = series(echo, "14N", "circular", "error")
    ax.plot(x, y, "-^", color=SLOT[1], ms=4.5, mec="white", label="14N (exists), echo swap")
    ax.axhline(4e-3, color=INK2, lw=1.0, ls=":")
    ax.text(0.55, 4.5e-3, "needed for Λ > 1.3", fontsize=7, color=INK2)
    ax.axhline(1.2e-3, color=MUTED, lw=1.0, ls="--")
    ax.text(0.55, 1.05e-3, "originally assumed", fontsize=7, color=INK2, va="top")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.45, 12)
    ax.set_ylim(5e-4, 1)
    ax.set_xlabel("rf field at the molecule (mT)")
    ax.set_ylabel("error per one-way swap (island noise)")
    ax.set_title("Island v2: an echo-protected swap fixes the 15N route", loc="left")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "fig2_island_v2_swap.png", dpi=220)
    plt.close(fig)


def main() -> None:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    fig_ladder(out)
    fig_island_v2(out)


if __name__ == "__main__":
    main()
