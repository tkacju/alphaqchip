#!/usr/bin/env python
"""Figures for the room-temperature ququart study (2026-10-20).

    PYTHONPATH=src python scripts/rtq_figures.py

Reads docs/rt_ququart/data/*.json and docs/rt_ququart/evidence_matrix.yaml; writes
docs/rt_ququart/figures/fig1..fig6. (fig7, the world-model graph, comes from
scripts/rtq_world_model.py.)
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import yaml
from matplotlib.colors import ListedColormap

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys import ququart_nv as nv
from alphaqchip.realphys import ququart_pair as qp
from alphaqchip.realphys.island_swap import Eigen

DOC = Path("docs/rt_ququart")
DATA = DOC / "data"
FIG = DOC / "figures"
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


def load(name: str) -> dict:
    return json.loads((DATA / name).read_text())


def fig_ladder() -> None:
    ev = yaml.safe_load((DOC / "evidence_matrix.yaml").read_text())
    rungs = ev["ladder_rungs"]
    systems = ev["ladder_systems"]
    order = ["rt", "rt_partial", "near_rt", "cryo", "calc", "none", "contradicted", "na"]
    colours = ["#1baf7a", "#a8dfc6", "#7fbde8", "#c9c8c3", "#6250d6", "#f4f3ef", "#e34948",
               "#ffffff"]
    names = {"rt": "shown at 293-300 K", "rt_partial": "partly shown at 293-300 K",
             "near_rt": "shown at 250 K", "cryo": "shown only < 100 K",
             "calc": "supported by calculation only", "none": "not demonstrated",
             "contradicted": "contradicted", "na": "not applicable / outside corpus"}
    grid = np.array([[order.index(ev["ladder"][s["id"]][r["id"]]) for r in rungs]
                     for s in systems])
    fig, ax = plt.subplots(figsize=(11.5, 4.6))
    ax.imshow(grid, cmap=ListedColormap(colours), vmin=-0.5, vmax=len(order) - 0.5,
              aspect="auto")
    ax.set_xticks(range(len(rungs)))
    ax.set_xticklabels([r["label"] for r in rungs], rotation=28, ha="right", fontsize=8)
    ax.set_yticks(range(len(systems)))
    ax.set_yticklabels([s["label"] for s in systems], fontsize=8)
    ax.grid(False)
    for i in range(len(systems)):
        for j in range(len(rungs)):
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec="white", lw=1.5))
            if ev["ladder"][systems[i]["id"]][rungs[j]["id"]] == "contradicted":
                ax.text(j, i, "x", ha="center", va="center", color="white", fontsize=11,
                        fontweight="bold")
    handles = [plt.Rectangle((0, 0), 1, 1, fc=c, ec=GRID) for c in colours]
    ax.legend(handles, [names[o] for o in order], loc="upper left", bbox_to_anchor=(1.01, 1.0),
              fontsize=7.5)
    ax.set_title("Where each system stands on the room-temperature ladder (evidence corpus "
                 "of 2026-10-20)", loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "fig1_rt_ladder.png", dpi=220)
    plt.close(fig)


def fig_spectrum() -> None:
    d = load("spin_model.json")
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.2))
    ax = axs[0]
    b0 = q.field_for()
    nu_e = q.G_MEAS * q.MU_B_OVER_H * b0
    thetas = np.arange(0, 90.5, 1.0)
    for mi, col in ((-1.0, SLOT[0]), (0.0, SLOT[2]), (1.0, SLOT[1])):
        curves: dict[str, list[float]] = {}
        for th in thetas:
            eg = Eigen(q.Quartet(b0_t=b0, theta=math.radians(th)))
            for ln in q.lines(eg):
                if ln.kind == "allowed" and abs(ln.mi[0] - mi) < 0.1:
                    key = f"{ln.ms[1]:+.1f}"
                    curves.setdefault(key, []).append((ln.f_hz - nu_e) / 1e6)
        for k, v in curves.items():
            ax.plot(thetas, v, color=col, lw=1.4,
                    label=f"m_I = {mi:+.0f}" if k == "-0.5" else None)
    ax.axvline(54.74, color=MUTED, lw=0.8, ls=":")
    ax.text(55.5, -52, "magic angle:\nsatellites merge", fontsize=7, color=INK2)
    ax.set_xlabel("field angle to the ZFS axis, theta (deg)")
    ax.set_ylabel("allowed line - nu_e (MHz), X band")
    ax.set_title("A. The nine allowed lines of 14N@C60-C9H8O", loc="left")
    ax.legend(fontsize=7, loc="upper right")
    ax = axs[1]
    for iso, col in (("14N", SLOT[1]), ("15N", SLOT[0])):
        rows = [r for r in d[f"crowding_{iso}"] if r["phi_deg"] == 0.0]
        ax.plot([r["theta_deg"] for r in rows], [r["max_pi_us"] for r in rows], color=col,
                lw=1.4, label=f"{iso}: slowest selective pi (1e-3 crosstalk)")
    ax.axhline(0.1 * q.T2_HAHN_RT * 1e6, color=INK2, lw=1.0, ls="--")
    ax.text(1, 0.1 * q.T2_HAHN_RT * 1e6 * 1.12, "10 % of the room-temperature Hahn T2",
            fontsize=7, color=INK2)
    ax.axhline(0.1 * q.T2_TQ_RT * 1e6, color=SLOT[7], lw=1.0, ls=":")
    ax.text(1, 0.1 * q.T2_TQ_RT * 1e6 * 0.72, "10 % of the triple-quantum T2", fontsize=7,
            color=SLOT[7])
    ax.set_yscale("log")
    ax.set_ylim(0.1, 60)
    ax.set_xlabel("field angle to the ZFS axis, theta (deg)")
    ax.set_ylabel("Gaussian selective pi length (us)")
    ax.set_title("B. Crowding sets the gate time; a 15N label helps", loc="left")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "fig2_spectrum_crowding.png", dpi=220)
    plt.close(fig)


def fig_coherence() -> None:
    d = load("spin_model.json")
    rc = load("routes_compare.json")
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.2))
    ax = axs[0]
    k = np.array([1, 2, 3])
    meas = np.array([q.T2_HAHN_RT, q.T2_DQ_RT, q.T2_TQ_RT]) * 1e6
    kk = np.linspace(1, 3, 50)
    ax.plot(kk, meas[0] / kk, color=SLOT[2], lw=1.4, label="slow field noise: T2(1)/k")
    ax.plot(kk, meas[0] / kk**2, color=SLOT[7], lw=1.4, ls="--",
            label="Markovian field noise: T2(1)/k^2")
    ax.scatter(k, meas, color=INK, zorder=4, label="measured, 295 K (Chen 2026)")
    ax.scatter([1], [q.T2_CPMG_RT * 1e6], color=SLOT[0], marker="D", zorder=4,
               label="CPMG, order 1 (38.2 us)")
    for model, col in (("rank1", SLOT[6]), ("rank2", SLOT[3])):
        for t1 in ("T1=174us", "T1=273us"):
            fl = d["t1_floor"][model][t1]
            ax.scatter([r["order"] + (0.06 if model == "rank2" else -0.06) for r in fl],
                       [r["t_floor_us"] for r in fl], marker="_", s=160, color=col,
                       label=f"T1 floor, {model} model" if t1 == "T1=174us" else None)
    ax.set_yscale("log")
    ax.set_xticks([1, 2, 3])
    ax.set_xlabel("coherence order Delta m_S")
    ax.set_ylabel("coherence time (us)")
    ax.set_title("A. Six coherences: slow field noise, then a phonon floor", loc="left")
    ax.legend(fontsize=6.8, loc="lower left")
    ax = axs[1]
    cts = rc["clock_transitions"]["theta_20"]["all"]
    sc = ax.scatter([c["B_mT"] for c in cts], [abs(c["curvature_MHz_per_mT2"]) for c in cts],
                    c=[abs(c["df_dD"]) for c in cts], cmap="viridis", s=26, vmin=0, vmax=1.4)
    cb = fig.colorbar(sc, ax=ax)
    cb.set_label("|df/dD| (ZFS-noise sensitivity)")
    ax.set_yscale("log")
    ax.set_xlim(0, 6)
    ax.axvspan(2.6, 6, color=GRID, alpha=0.5)
    ax.text(2.8, 25, "no clock transitions\nfrom 2.6 mT up to 60 mT\n(nor at X band)",
            fontsize=7.5, color=INK2)
    ax.set_xlabel("field (mT), theta = 20 deg")
    ax.set_ylabel("|d2f/dB2| at the clock point (MHz/mT^2)")
    ax.set_title("B. Clock transitions exist only in the mixed low-field regime", loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "fig3_coherence.png", dpi=220)
    plt.close(fig)


def fig_pumping() -> None:
    ra = load("route_a.json")
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.1))
    ax = axs[0]
    scan = ra["pumping"]["scan_p0_scramble"]
    for scr, col in zip((0.0, 0.01, 0.03, 0.1, 0.3), SLOT, strict=False):
        rows = [r for r in scan if r["p_scramble"] == scr]
        ax.plot([r["p0"] for r in rows], [r["P0"] for r in rows], color=col, lw=1.6,
                label=f"scramble {scr:g} per reset")
    p0s = np.linspace(0.7, 1.0, 31)
    ax.plot(p0s, [nv.ideal_steady_state(p)[0] for p in p0s], color=INK, lw=1.0, ls=":",
            label="reverse-pumping limit")
    ax.axvspan(0.8, 0.9, color=GRID, alpha=0.6)
    ax.text(0.805, 0.42, "NV room-temperature\nreset range", fontsize=7, color=INK2)
    ax.axhline(0.866, color=INK2, lw=0.8, ls="--")
    ax.text(0.705, 0.875, "0.866: needed for certified 4D (ideal gates)", fontsize=6.6,
            color=INK2)
    ax.set_xlabel("NV m_S = 0 population after optical reset")
    ax.set_ylabel("steady-state P(|0>) of the ququart")
    ax.set_ylim(0.35, 1.0)
    ax.set_title("A. Pumping: NV reset and backaction set P0", loc="left")
    ax.legend(fontsize=6.6, loc="lower right")
    ax = axs[1]
    h = nv.Hybrid()
    for r_nm, col in ((4.0, SLOT[2]), (6.0, SLOT[0]), (10.0, SLOT[1])):
        h = nv.Hybrid(r_nm=r_nm)
        g = {j: h.couplings(h.matching_field(j, 1.0), j, 1.0)["pump_hz"] for j in (3, 2, 1)}
        res = nv.pump(nv.PumpSpec(), g, rounds=59)
        t = np.arange(len(res["history"])) * res["t_round_us"]
        ax.plot(t, res["history"], color=col, label=f"{r_nm:.0f} nm (g_mid "
                f"{g[2] / 1e3:.0f} kHz)")
    ax.set_xlim(0, 150)
    ax.set_xlabel("time (us), rounds of steps j = 3, 2, 1")
    ax.set_ylabel("P(|0>)")
    ax.set_title("B. Time to the steady state (p0 = 0.85)", loc="left")
    ax.legend(fontsize=7, loc="lower right")
    ax = axs[2]
    pp = np.logspace(-4, 0, 60)
    for n_nv, col in ((5.0, SLOT[2]), (20.0, SLOT[3]), (100.0, SLOT[7])):
        n_f = nv.fullerene_photons_per_reset(n_nv)
        ax.plot(pp, [nv.scramble_probability(n_f, p) for p in pp], color=col,
                label=f"NV absorbs {n_nv:.0f} photons -> fullerene {n_f:.1f}")
    ax.axhline(0.01, color=INK2, lw=0.8, ls="--")
    ax.text(1.2e-4, 0.0125, "1 % per reset", fontsize=7, color=INK2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("scramble probability per absorbed photon (unknown)")
    ax.set_ylabel("scramble probability per NV reset")
    ax.set_title("C. Optical backaction budget (532 nm, [I])", loc="left")
    ax.legend(fontsize=6.6, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig4_pumping.png", dpi=220)
    plt.close(fig)


def fig_readout() -> None:
    ra = load("route_a.json")["readout"]
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.1),
                            gridspec_kw={"width_ratios": [1, 1, 1.35]})
    labels = ["-3/2", "-1/2", "+1/2", "+3/2"]
    for ax, name in zip(axs[:2], ("literature components", "target"), strict=True):
        c = np.array(ra[name]["confusion"])
        ax.imshow(c, cmap="Blues", vmin=0, vmax=1)
        ax.grid(False)
        for i in range(4):
            for j in range(4):
                ax.text(j, i, f"{c[i, j]:.2f}", ha="center", va="center", fontsize=8,
                        color="white" if c[i, j] > 0.5 else INK)
        ax.set_xticks(range(4))
        ax.set_xticklabels(labels)
        ax.set_yticks(range(4))
        ax.set_yticklabels(labels)
        ax.set_xlabel("prepared m_S")
        ax.set_ylabel("read m_S")
        ax.set_title(f"{'A' if name.startswith('lit') else 'B'}. {name}: "
                     f"F = {ra[name]['assignment_fidelity']:.2f}", loc="left")
    ax = axs[2]
    sens = ra["one_at_a_time_from_target"]
    pretty = {"j_zz_hz": "NV-molecule coupling (1 -> 0.24 MHz)",
              "nv_prep_error": "NV preparation error (2 -> 15 %)",
              "t2_nv_s": "NV echo T2 (100 -> 20 us)",
              "inversion_error": "fullerene inversion error (0.5 -> 2 %)",
              "write_s": "nuclear write time (5 -> 30 us)",
              "write_error": "nuclear write error (0.5 -> 2 %)",
              "nuclear_readout_fidelity": "nuclear readout (99 -> 96 %)",
              "t1_s": "fullerene T1 (273 -> 174 us)"}
    names = [pretty.get(s["degraded_to_literature"], s["degraded_to_literature"])
             for s in sens]
    vals = [s["assignment_fidelity"] for s in sens]
    ax.barh(range(len(vals)), vals, color=SLOT[0])
    ax.axvline(ra["target"]["assignment_fidelity"], color=INK2, lw=1.0, ls="--")
    ax.set_yticks(range(len(vals)))
    ax.set_yticklabels(names, fontsize=7)
    ax.set_xlim(0.4, 1.0)
    ax.invert_yaxis()
    ax.set_xlabel("assignment fidelity, one input degraded")
    ax.set_title("C. What limits four-outcome readout", loc="left")
    fig.tight_layout()
    fig.savefig(FIG / "fig5_readout.png", dpi=220)
    plt.close(fig)


def fig_pair() -> None:
    pr = load("pair.json")
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.1))
    ax = axs[0]
    cols = {"14N same m_I, same orientation": SLOT[7], "14N m_I +1 / -1": SLOT[2],
            "14N same m_I, 20 / 70 deg": SLOT[3], "14N / 15N heteropair": SLOT[0]}
    for cfg, col in cols.items():
        rows = [r for r in pr["cz_scan"] if r["config"] == cfg]
        ax.plot([r["r_nm"] for r in rows], [max(r["cz_error"], 1e-5) for r in rows], "-o",
                color=col, ms=3.5, lw=1.4, label=cfg)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("molecule-molecule distance (nm), r perpendicular to B0")
    ax.set_ylabel("CZ_4 process infidelity (no decoherence)")
    ax.set_title("A. The Ising picture fails for close or alike pairs", loc="left")
    ax.legend(fontsize=6.6, loc="lower left")
    ax = axs[1]
    rows = pr["phi4"]["rows"]
    for (sc, col) in zip(dict.fromkeys(r["scenario"] for r in rows), SLOT, strict=False):
        rr = [r for r in rows if r["scenario"] == sc]
        ax.plot([r["P0"] for r in rr], [r["F"] for r in rr], "-o", ms=3, lw=1.4, color=col,
                label=sc)
    for y, t in ((0.25, "entangled (F > 1/4)"), (0.75, "certified 4D (F > 3/4)")):
        ax.axhline(y, color=INK2, lw=0.8, ls="--")
        ax.text(0.26, y + 0.012, t, fontsize=7, color=INK2)
    ax.axvline(qp.thermal_ququart()[0], color=MUTED, lw=0.8, ls=":")
    ax.text(0.262, 0.93, "thermal,\n295 K", fontsize=6.6, color=INK2)
    ax.set_xlabel("ground population P0 of each ququart")
    ax.set_ylabel("<Phi4|rho|Phi4> (physical density matrix)")
    ax.set_xlim(0.24, 1.01)
    ax.set_ylim(0, 1)
    ax.set_title("B. |Phi4> needs pumping and protected gates", loc="left")
    ax.legend(fontsize=6.0, loc="upper left", bbox_to_anchor=(0.04, 0.72))
    ax = axs[2]
    p0s = np.linspace(0.25, 1.0, 200)
    dist = [qp.hs_distance_to_mixed(np.kron(np.diag(qp.diagonal_ququart(p)),
                                            np.diag(qp.diagonal_ququart(p)))
                                    .astype(np.complex128)) for p in p0s]
    ax.plot(p0s, dist, color=SLOT[0], label="pumped pair rho(P0) x rho(P0)")
    ax.axhline(qp.SEPARABLE_RADIUS_16, color=SLOT[7], lw=1.0, ls="--")
    ax.text(0.26, qp.SEPARABLE_RADIUS_16 * 1.15, "separable ball (Gurvits-Barnum 2002)",
            fontsize=7, color=SLOT[7])
    for b in pr["phi4"]["thermal_ball"]:
        if b["T_K"] == 295.0:
            ax.scatter([b["P(m=-3/2)"]], [b["hs_distance"]], zorder=4, s=22,
                       label=f"thermal 295 K, {b['band']}")
    ax.set_yscale("log")
    ax.set_xlabel("P0 per ququart")
    ax.set_ylabel("||rho - I/16||_2 (invariant under any gate)")
    ax.set_title("C. Thermal 295 K states stay separable", loc="left")
    ax.legend(fontsize=6.6, loc="lower right")
    fig.tight_layout()
    fig.savefig(FIG / "fig6_pair.png", dpi=220)
    plt.close(fig)


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    fig_ladder()
    fig_spectrum()
    fig_coherence()
    fig_pumping()
    fig_readout()
    fig_pair()


if __name__ == "__main__":
    main()
