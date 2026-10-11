"""Figures of the room-temperature logical-qubit program (Phase 10).

Reads results/rt_program/{nv_slice,platform_slices,noise_channels,validation}.json and the
evidence database; writes results/rt_program/figures/*.png.

    PYTHONPATH=src python scripts/rt_figures.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from alphaqchip.evidence import load_evidence
from alphaqchip.spin import nv_relaxation as rel
from alphaqchip.spin.nv_photophysics import OpticalCycle, readout_coherence

RES = Path("results/rt_program")
FIG = RES / "figures"
UNITS = {"s": 1.0, "ms": 1e-3, "us": 1e-6, "ns": 1e-9}


def load(name: str) -> dict:
    return json.loads((RES / name).read_text())


def fig_coherence() -> None:
    db = load_evidence()
    rows = []
    for r in db.records:
        if (
            r.quantity in ("T1", "T2_hahn", "T2_star", "T2")
            and r.value is not None
            and r.unit in UNITS
        ):
            t = r.temperature_K
            if t is not None and t < 240:
                continue
            rows.append(
                (r.platform, r.quantity, r.value * UNITS[r.unit], r.usable_as_parameter, r.id)
            )
    fig, ax = plt.subplots(figsize=(9, 4.8))
    plats = sorted({p for p, *_ in rows})
    colors = {"T1": "C0", "T2_hahn": "C1", "T2": "C3", "T2_star": "C2"}
    x = 0
    ticks, labels = [], []
    for p in plats:
        start = x
        for q, v, ok, rid in [(q, v, ok, rid) for pp, q, v, ok, rid in rows if pp == p]:
            ax.bar(
                x,
                v,
                color=colors[q],
                hatch=None if ok else "//",
                edgecolor="k",
                alpha=0.85 if ok else 0.4,
            )
            ax.text(
                x,
                v * 1.2,
                rid.split(".", 1)[1][:22],
                rotation=90,
                fontsize=6,
                ha="center",
                va="bottom",
            )
            x += 1
        ticks.append(0.5 * (start + x - 1))
        labels.append(p)
        x += 1
    ax.set_yscale("log")
    ax.set_ylim(top=100)
    ax.set_ylabel("time (s), 250-300 K records")
    ax.set_xticks(ticks, labels, rotation=0, fontsize=8)
    for q, c in colors.items():
        ax.bar(0, 0, color=c, label=q)
    ax.bar(0, 0, color="w", hatch="//", edgecolor="k", label="not usable (abstract only)")
    ax.legend(fontsize=7, loc="upper right")
    ax.set_title("Room-temperature coherence in the evidence database")
    fig.tight_layout()
    fig.savefig(FIG / "coherence.png", dpi=150)
    plt.close(fig)


def fig_error_budget(ch: dict) -> None:
    fig, ax = plt.subplots(figsize=(8, 4))
    names = list(ch["sets"])
    comps = ["syndrome flip", "data Z dark (mean)", "data Z readout (mean)", "P(>=2 data hit)"]
    width = 0.8 / len(names)
    for i, n in enumerate(names):
        st = next(iter(ch["sets"][n]["stabilizers"].values()))
        hits = st["hit_count_distribution"]
        vals = [
            st["syndrome_flip"],
            float(np.mean(st["data_z_dark"])),
            float(np.mean(st["data_z_readout"])),
            float(sum(hits[2:])),
        ]
        ax.bar(np.arange(len(comps)) + i * width, vals, width, label=n)
    ax.set_yscale("log")
    ax.set_xticks(np.arange(len(comps)) + 0.4 - width / 2, comps, fontsize=8)
    ax.set_ylabel("probability per stabilizer measurement")
    ax.set_title("NV register: error budget of one weight-4 stabilizer (five-qubit code)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "error_budget.png", dpi=150)
    plt.close(fig)


def fig_leakage(val: dict, nv: dict) -> None:
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    rows = val["lindblad_spectator"]
    t = [r["duration_s"] * 1e3 for r in rows]
    axs[0].plot(t, [r["qutip_lindblad"] for r in rows], "o-", label="QuTiP Lindblad (full S=1)")
    axs[0].plot(t, [r["event_model"] for r in rows], "s--", label="event model (+1 jumps)")
    axs[0].set_xlabel("DD duration (ms)")
    axs[0].set_ylabel("spectator 13C error")
    axs[0].set_title("T1 jumps into mS=+1 dephase the data")
    axs[0].legend(fontsize=8)
    res = nv["results"]
    a, dark = [], []
    for k, r in res.items():
        if k.startswith("five_qubit/bound_"):
            a.append(float(k.split("_")[-1].replace("kHz", "")))
            dark.append(np.mean([m["data_z_dark"] for m in r["marginals_per_stabilizer"]]))
    axs[1].plot(a, dark, "o-", label="bound: T1 entries only")
    real = res["five_qubit/realistic"]["marginals_per_stabilizer"]
    axs[1].axhline(
        np.mean([m["data_z_dark"] for m in real]),
        color="C3",
        ls="--",
        label="realistic: computed init (p+1 = 0.16) + lattice gates",
    )
    axs[1].set_xscale("log")
    axs[1].set_yscale("log")
    axs[1].set_xlabel("data coupling A (kHz)")
    axs[1].set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    axs[1].minorticks_off()
    axs[1].set_ylabel("data Z per stabilizer (dark period)")
    axs[1].legend(fontsize=7)
    axs[1].set_title("Leakage-driven data errors")
    fig.tight_layout()
    fig.savefig(FIG / "leakage.png", dpi=150)
    plt.close(fig)


def fig_crowding(nv: dict) -> None:
    reg = nv["computed_register"]["selected"]
    fig, ax = plt.subplots(figsize=(7, 4))
    for i, g in enumerate(reg["gates"]):
        ax.scatter(
            g["duration"] * 1e6,
            g["target_error"] + sum(g["spectator_error"]),
            s=60,
            label=f"target {i}: A_par {reg['a_par_hz'][i] / 1e3:.1f} kHz, k={g['order']}",
        )
    ax.set_xlabel("CROT duration (us)")
    ax.set_ylabel("target + crosstalk error")
    ax.set_yscale("log")
    ax.set_title(
        f"Computed lattice register (seed {reg['seed']}): DD gates at 0.62 T, 0.1 ns timing"
    )
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "crowding.png", dpi=150)
    plt.close(fig)


def fig_readout() -> None:
    cyc = OpticalCycle(excitation=50e6)
    a = np.logspace(3, 5, 25)
    fig, ax = plt.subplots(figsize=(7, 4))
    for n in (300, 3000, 20000):
        p = [
            0.25 * sum(1 - abs(readout_coherence(cyc, x, n, 1e-6, f)) for f in (True, False))
            for x in a
        ]
        ax.plot(a / 1e3, p, label=f"N = {n} repetitions")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("data coupling A_par (kHz)")
    ax.set_xticks([1, 3, 10, 30, 100], ["1", "3", "10", "30", "100"])
    ax.set_ylabel("data Z per syndrome readout")
    ax.set_title(
        "Readout back-action (exact optical-cycle model)\n"
        "measured anchors: 96 % in 20,000 reps / 120 ms (Dreau 2013); 83 % in 3000 / 20 ms",
        fontsize=9,
    )
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "readout.png", dpi=150)
    plt.close(fig)


def fig_correlated(ch: dict) -> None:
    fig, axs = plt.subplots(1, len(ch["sets"]), figsize=(10, 3.8))
    for ax, (name, s) in zip(np.atleast_1d(axs), ch["sets"].items(), strict=True):
        st = next(iter(s["stabilizers"].values()))
        k = np.arange(len(st["hit_count_distribution"]))
        ax.bar(k - 0.2, st["hit_count_distribution"], 0.4, label="correlated (sampled)")
        ax.bar(k + 0.2, st["hit_count_independent_model"], 0.4, label="independent, same marginals")
        ax.set_yscale("log")
        ax.set_ylim(1e-6, 1)
        ax.set_xlabel("data qubits with Z in one stabilizer measurement")
        ax.set_title(name, fontsize=9)
        ax.legend(fontsize=7)
    fig.suptitle("Correlated data errors: one electron event hits every nucleus")
    fig.tight_layout()
    fig.savefig(FIG / "correlated.png", dpi=150)
    plt.close(fig)


def fig_logical(nv: dict) -> None:
    res = nv["results"]
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    ax = axs[0, 0]
    for code in ("five_qubit", "phase_flip_3"):
        a, e, b1, b2 = [], [], [], []
        for k, r in res.items():
            if k.startswith(f"{code}/bound_"):
                a.append(float(k.split("_")[-1].replace("kHz", "")))
                e.append(r["eps_round"])
                b2.append(r["baselines"]["B2_best_weakest"])
                b1.append(r["baselines"]["B1_dark"])
        tag = " (bound)" if code == "five_qubit" else " (bound; diagnostic, Z errors only)"
        ax.plot(a, e, "o-", label=code + tag)
    ax.plot(a, b2, "k--", label="best physical memory (B2, weakest)")
    ax.plot(a, b1, "k:", label="13C in the dark (B1)")
    ax.axhline(0.05, color="r", lw=0.8, label="gate C2 limit 0.05")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("data coupling A (kHz)")
    ax.set_ylabel("logical error per round")
    ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
    ax.minorticks_off()
    ax.legend(fontsize=7)
    ax.set_title("NV star register, bound set")
    ax = axs[0, 1]
    lad = [(k.split("/", 2)[2], r) for k, r in res.items() if k.startswith("five_qubit/ladder/")]
    ax.barh(range(len(lad)), [r["eps_round"] for _, r in lad], color="C1")
    ax.scatter(
        [r["baselines"]["B2_best_weakest"] for _, r in lad],
        range(len(lad)),
        color="k",
        marker="|",
        s=200,
        label="B2 over the same round time",
    )
    ax.set_yticks(range(len(lad)), [n for n, _ in lad], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlabel("logical error per round (five-qubit)")
    ax.set_title("Sensitivity ladder: realistic -> bound")
    ax.legend(fontsize=7)
    ax = axs[1, 0]
    t1s, best, b2 = [], [], []
    for v in nv["t1_scan"].values():
        t1s.append(v["t1_s"])
        bb = v["by_coupling"][v["best"]]
        best.append(bb["eps_round_upper"])
        b2.append(bb["B2_weakest"])
    ax.plot(np.array(t1s) * 1e3, best, "o-", label="best five-qubit (bound, best A)")
    ax.plot(np.array(t1s) * 1e3, b2, "k--", label="B2 (weakest) over its round")
    lo, hi = rel.t1(330.0) * 1e3, rel.t1(250.0) * 1e3
    ax.axvspan(lo, hi, color="C2", alpha=0.2, label="NV T1 at 250-330 K (Cambria fit)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("electron T1 (ms)")
    ax.set_ylabel("logical error per round")
    ax.legend(fontsize=7)
    ax.set_title("Required electron T1 for break-even")
    ax = axs[1, 1]
    sets = sorted({k.split("/")[0] for k in nv["surface"]})
    for s in sets:
        ds = [3, 5]
        ax.plot(ds, [nv["surface"][f"{s}/d{d}"]["eps_round"] for d in ds], "o-", label=s)
    ax.set_xlabel("surface-code distance")
    ax.set_ylabel("logical error per round")
    ax.set_title("Distance scaling on one NV (star register)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "logical.png", dpi=150)
    plt.close(fig)


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    nv = load("nv_slice.json")
    ch = load("noise_channels.json")
    val = load("validation.json")
    fig_coherence()
    fig_error_budget(ch)
    fig_leakage(val, nv)
    fig_crowding(nv)
    fig_readout()
    fig_correlated(ch)
    fig_logical(nv)
    print(sorted(p.name for p in FIG.glob("*.png")))


if __name__ == "__main__":
    main()
