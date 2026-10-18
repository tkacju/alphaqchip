#!/usr/bin/env python
"""Figures for the full-physics replacements (2026-10-18).

Colours: the dataviz reference palette (categorical slots in fixed order; text in ink tokens).

    python scripts/real_physics_figures.py <outdir> [swap] [brown] [nv] [lambda]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RES = Path("results/real_physics")
SLOT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK, INK2, MUTED, GRID, SURF = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df", "#fcfcfb"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "axes.linewidth": 0.8,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "figure.facecolor": "white", "axes.facecolor": "white", "legend.frameon": False,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
})


def label_end(ax, x, y, text, color, dx=1.08, va="center"):
    ax.annotate(text, (x, y), xytext=(x * dx, y), color=INK, fontsize=8, va=va,
                ha="left", arrowprops=None)
    ax.plot([x], [y], "o", ms=4, color=color, mec="white", mew=1.2, zorder=5)


# --------------------------------------------------------------------- island swap
def fig_swap(out: Path) -> None:
    d = json.loads((RES / "island_swap" / "scan_rwa_B0_0.15.json").read_text())["rows"]
    ex = json.loads((RES / "island_swap" / "designed_exact.json").read_text())
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    series = [("14N", "linear", "error_markov_T2_plus_quasistatic", SLOT[1],
               "14N derivative (exists), linear rf"),
              ("15N", "linear", "error_markov_T2_plus_quasistatic", SLOT[0],
               "15N-labelled derivative, linear rf"),
              ("15N", "circular", "error_markov_T2_plus_quasistatic", SLOT[2],
               "15N-labelled, circular rf")]
    for iso, pol, key, col, lab in series:
        rows = sorted([r for r in d if r["isotope"] == iso and r["polarization"] == pol],
                      key=lambda r: r["B1_mT"])
        x = np.array([r["B1_mT"] for r in rows])
        y = np.array([r[key] for r in rows])
        ax.plot(x, y, "-", color=col, label=lab, zorder=3)
        ax.plot(x, y, "o", ms=4.5, color=col, mec="white", mew=1.0, zorder=4)
    # 15N circular with 3x slow-bath tracking: one point at 6 mT (computed separately)
    trk = RES / "island_swap" / "tracking_points.json"
    if trk.exists():
        for p in json.loads(trk.read_text()):
            ax.plot([p["B1_mT"]], [p["error"]], marker="D", ms=6, color=SLOT[2], mec=INK,
                    mew=0.8, zorder=6, linestyle="none")
            ax.annotate(p["label"], (p["B1_mT"], p["error"]), xytext=(-9, -3),
                        textcoords="offset points", fontsize=7.5, color=INK2, ha="right",
                        va="center")
    ax.axhline(1.2e-3, color=INK2, lw=1.1, ls="--", zorder=2)
    ax.text(0.052, 1.32e-3, "assumed by the island design: 1.2e-3 (t/(2T2), perfect pulses)",
            fontsize=7.5, color=INK2)
    ax.axhline(4e-3, color=INK2, lw=1.1, ls=":", zorder=2)
    ax.text(0.052, 4.4e-3, "needed for Λ > 1.3: ≤ 4e-3", fontsize=7.5, color=INK2)
    ax.axvline(6.0, color=MUTED, lw=0.9, ls="-", zorder=1)
    ax.text(6.4, 2.6e-4, "design\npoint", fontsize=7.5, color=INK2, va="bottom")
    ax.plot([6.0], [ex["error"]], marker="s", ms=6.5, color=SLOT[1], mec=INK, mew=0.8, zorder=7,
            linestyle="none")
    ax.annotate("exact integration (no rotating-wave\napproximation) at the design point: "
                f"{ex['error']:.2f}",
                (6.0, ex["error"]), xytext=(-12, 14), textcoords="offset points", fontsize=7.5,
                color=INK2, ha="right")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.045, 12)
    ax.set_ylim(2e-4, 1.5)
    ax.set_xlabel("rf field B1 at the molecule (mT)")
    ax.set_ylabel("error per one-way swap")
    ax.set_title("Simulated electron-to-nitrogen swap, N@C60-C9H8O at 0.15 T",
                 loc="left", fontsize=9.5)
    ax.legend(loc="lower left", fontsize=7.5, ncol=1)
    fig.tight_layout()
    fig.savefig(out / "fig3_island_swap.png", dpi=220)
    plt.close(fig)


# --------------------------------------------------------------------- Brown 2011
def fig_brown(out: Path) -> None:
    grid = json.loads((RES / "swap" / "calibration_grid.json").read_text())
    bud = json.loads((RES / "swap" / "budget.json").read_text())
    best = grid["rows"][0]
    meas = grid["measured"]
    fig, axs = plt.subplots(1, 3, figsize=(10.6, 3.7),
                            gridspec_kw={"width_ratios": [1.1, 1.25, 0.95]})
    # A: measured vs simulated
    ax = axs[0]
    keys = [("X", "±X"), ("Y", "±Y"), ("Z", "±Z"), ("BB1_X", "+X, BB1")]
    sim = {"X": best["plain"]["X"], "Y": best["plain"]["Y"], "Z": best["plain"]["Z"],
           "BB1_X": best["bb1"]["+X"]}
    x = np.arange(len(keys))
    ax.bar(x - 0.19, [meas[k] for k, _ in keys], 0.36, color=INK2, label="measured (Brown 2011)",
           yerr=[grid["sigma_meas"]] * len(keys), error_kw={"ecolor": INK, "lw": 0.8, "capsize": 2})
    ax.bar(x + 0.19, [sim[k] for k, _ in keys], 0.36, color=SLOT[0], label="simulated (best fit)")
    ax.set_xticks(x, [lab for _, lab in keys])
    ax.set_ylim(0.8, 1.0)
    ax.set_ylabel("two-way state fidelity")
    ax.set_title("A. The experiment, reproduced", loc="left")
    ax.legend(loc="upper left", fontsize=7)
    # B: error budget (mean gain over the consistent sets)
    ax = axs[1]
    names = list(bud["sets"][0]["removed"].keys())
    gains = np.array([[s_["removed"][n]["gain"] for n in names] for s_ in bud["sets"]])
    mean, lo, hi = gains.mean(0), gains.min(0), gains.max(0)
    order = np.argsort(mean)
    y = np.arange(len(names))
    ax.barh(y, mean[order], 0.6, color=SLOT[0])
    ax.errorbar(mean[order], y, xerr=[mean[order] - lo[order], hi[order] - mean[order]], fmt="none",
                ecolor=INK, lw=0.8, capsize=2)
    short = {n: n.split(" (")[0] for n in names}
    ax.set_yticks(y, [short[names[i]] for i in order], fontsize=7.5)
    ax.set_xlabel("process fidelity regained if removed")
    tot = np.mean([s_["infidelity"] for s_ in bud["sets"]])
    ax.set_title(f"B. Where the {tot:.0%} error comes from", loc="left")
    # C: selective pulse length
    ax = axs[2]
    sc = bud["selective_pulse_scan_at_best_fit"]
    ax.plot([r["t_mw_sel_ns"] for r in sc], [r["F_pro"] for r in sc], "-o", color=SLOT[0], ms=4,
            mec="white", mew=1.0)
    ax.axvline(80, color=MUTED, lw=0.9, ls="--")
    ax.text(80.5, ax.get_ylim()[0], "Brown:\n'typical 80 ns'", fontsize=7, color=INK2, va="bottom")
    ax.axvline(88, color=MUTED, lw=0.9, ls=":")
    ax.text(88.5, ax.get_ylim()[1], "other line turns\nexactly 4π", fontsize=7, color=INK2,
            va="top")
    ax.set_xlabel("selective π length (ns)")
    ax.set_ylabel("two-way process fidelity")
    ax.set_title("C. Pulse length", loc="left")
    fig.tight_layout()
    fig.savefig(out / "fig4_brown_reproduction.png", dpi=220)
    plt.close(fig)


# --------------------------------------------------------------------- NV ab initio
def fig_nv(out: Path, tag: str) -> None:
    d = json.loads((RES / "nv_nogo" / f"nogo_{tag}.json").read_text())
    budget = 2.5e-4
    fig, axs = plt.subplots(1, 2, figsize=(10.4, 4.0), gridspec_kw={"width_ratios": [1.0, 1.2]})
    # A: point-dipole error vs distance, trustworthy tensors only
    ax = axs[0]
    pe = d["point_dipole_error"]
    r = np.array(pe["r_nm"])
    e = np.array(pe["rel_error"])
    src = np.array(pe["source"])
    dft = src == "dft"
    far = (src != "dft") & (r >= 0.6)
    ax.plot(r[far], e[far], "o", ms=2.2, color=SLOT[0], alpha=0.45, mec="none",
            label="dipolar field of the DFT spin density")
    ax.plot(r[dft], e[dft], "o", ms=5, color=SLOT[1], mec="white", mew=0.8,
            label="cluster atom: full DFT tensor (contact + dipolar)")
    ax.axvspan(0.36, 0.6, color=GRID, alpha=0.6, lw=0)
    ax.text(0.48, 4.5e-3, "not\nresolved", fontsize=6.8, color=INK2, ha="center",
            va="bottom")
    ax.axvline(0.7, color=MUTED, lw=0.9, ls="--")
    ax.text(0.72, 2.2, "Phases III-IV:\npoint dipole beyond 0.7 nm", fontsize=7, color=INK2,
            va="top")
    ax.set_yscale("log")
    ax.set_xlim(0.1, 2.5)
    ax.set_ylim(3e-3, 5)
    ax.set_xlabel("distance from the vacancy (nm)")
    ax.set_ylabel("relative error of the point dipole")
    ax.set_title("A. The point dipole fails near the NV", loc="left")
    ax.legend(loc="lower right", fontsize=6.8)
    # B: every resolved symmetric pair at 300 K: gate floor (realistic control) vs leakage
    ax = axs[1]
    rows = [o for o in d["orbits"] if o["resolved"] and "leak_3T" in o]
    win = [o for o in rows if o["r_nm"] >= 0.7]
    near = [o for o in rows if o["r_nm"] < 0.7]
    for grp, col, lab, ms in ((win, SLOT[0], f"pairs beyond 0.7 nm ({len(win)})", 3.2),
                              (near, SLOT[1], f"near pairs, resolved ({len(near)})", 6)):
        ax.plot([o["floor_realistic"] for o in grp], [o["leak_3T"] for o in grp], "o", ms=ms,
                color=col, mec="white" if ms > 4 else "none", mew=0.8, alpha=0.85, label=lab)
    ax.axvline(budget, color=INK2, lw=1.0, ls=":")
    ax.axhline(budget, color=INK2, lw=1.0, ls=":")
    ax.fill_between([1e-7, budget], 1e-8, budget, color=SLOT[2], alpha=0.12, lw=0)
    s_ = d["summary"]
    need = d["realistic_control"]["a_perp_needed_hz"] / 1e3
    ax.text(1.4e-7, 3e-6, "pass region: empty\n\n"
            f"{s_['near_orbits_unresolved']} further near pairs are not resolved\n"
            f"by the cluster; a gate within budget needs\nA⊥ ≥ {need:.0f} kHz, "
            "which leaks ≥ 37x the\nbudget at 3 T (see text)", fontsize=6.8, color=INK2,
            va="center")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-7, 3e-2)
    ax.set_ylim(1e-8, 2)
    ax.set_xlabel("T1 error of the fastest entangling gate, rf ≤ 20 kHz (300 K)")
    ax.set_ylabel("readout leakage per block (3 T)")
    ax.set_title("B. Every symmetric 13C pair at 300 K", loc="left")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "fig5_nv_abinitio.png", dpi=220)
    plt.close(fig)


# --------------------------------------------------------------------- island Lambda
def fig_lambda(out: Path) -> None:
    gate = json.loads(Path("docs/experimental_gate0/data/fullerene_gate.json").read_text())
    rows = [r for r in gate["C_requirement_scan"] if abs(r["t2n_s"] - 0.1) < 1e-9]
    sim = json.loads((RES / "island_swap" / "island_lambda_at_simulated_swap.json").read_text())
    fig, ax = plt.subplots(figsize=(6.6, 3.8))
    xs = [r["swap"] for r in rows]
    ys = [r["Lambda_5_7"]["Lambda"] for r in rows]
    lo = [r["Lambda_5_7"]["Lambda"] - r["Lambda_5_7"]["lo"] for r in rows]
    hi = [r["Lambda_5_7"]["hi"] - r["Lambda_5_7"]["Lambda"] for r in rows]
    ax.errorbar(xs, ys, yerr=[lo, hi], fmt="-o", color=SLOT[0], ms=4.5, mec="white", mew=1.0,
                capsize=2, lw=1.6, label="Gate 0 requirement scan (T2n 0.1 s)")
    for k, r in enumerate(sim["rows"]):
        lam = r["Lambda_5_7"]
        ax.errorbar([r["swap_error"]], [lam["Lambda"]],
                    yerr=[[lam["Lambda"] - lam["lo"]], [lam["hi"] - lam["Lambda"]]], fmt="D",
                    color=SLOT[2], mec=INK, mew=0.7, ms=6, capsize=2,
                    label="at a simulated swap" if k == 0 else None)
        ax.annotate(r["label"], (r["swap_error"], lam["Lambda"]), xytext=(7, 6 - 12 * k),
                    textcoords="offset points", fontsize=7, color=INK2)
    ax.axhline(1.0, color=INK2, lw=1.0, ls="--")
    ax.text(1.05e-3, 1.01, "Λ = 1: error correction stops helping", fontsize=7, color=INK2,
            va="bottom")
    ax.axvline(1.2e-3, color=MUTED, lw=0.9, ls=":")
    ax.text(1.25e-3, 1.66, "assumed\n1.2e-3", fontsize=7, color=INK2, va="top")
    ax.text(1.05e-3, 0.905,
            "not shown: the 14N swap as specified,\n0.41 per swap (Λ < 1, off scale)",
            fontsize=7, color=INK2, va="center")
    ax.set_xscale("log")
    ticks = [1e-3, 2e-3, 4e-3, 1e-2, 2e-2, 3e-2]
    ax.set_xticks(ticks, ["0.001", "0.002", "0.004", "0.01", "0.02", "0.03"])
    ax.minorticks_off()
    ax.set_xlim(1.0e-3, 3.6e-2)
    ax.set_xlabel("single-molecule swap error per transfer")
    ax.set_ylabel("Λ (d 5 → 7)")
    ax.set_title("The island's error suppression at the simulated swap", loc="left")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "fig6_island_lambda.png", dpi=220)
    plt.close(fig)


def main() -> None:
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    which = set(sys.argv[2:]) or {"swap", "brown", "nv", "lambda"}
    if "swap" in which:
        fig_swap(out)
    if "brown" in which:
        fig_brown(out)
    if "nv" in which:
        fig_nv(out, "c33_b3lyp_ideal")
    if "lambda" in which:
        fig_lambda(out)


if __name__ == "__main__":
    main()
