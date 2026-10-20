#!/usr/bin/env python
"""Room-temperature ququart study, loop 1: the full 12-level model of N@C60-C9H8O.

    PYTHONPATH=src python scripts/rtq_spin_model.py

Computes:
1. Validation: ENDOR frequencies at the two fields of Chen et al. (3441 G, 3463 G) against the
   measured 6.8 / 9.0 / 22.8 / 24.9 MHz.
2. Spectral crowding vs the field direction theta (ZFS frame) for 14N and for a 15N-labelled
   derivative (A from the moment ratio; not synthesised), at X band:
   - the nearest drivable neighbour of every allowed line;
   - the Gaussian selective pi length for 1e-3 first-order crosstalk.
3. Exact 12-level selective pi pulses at the best and worst orientations: infidelity and
   population moved out of the target manifold.
4. Controllability (dynamical Lie algebra dimension):
   - four-level single-carrier model with and without ZFS;
   - 12 levels with microwave-only, microwave + forbidden, and microwave + rf control sets.
5. The nuclear memory: rf pi times for the 14N ENDOR lines vs the room-temperature electron
   T2, and the dimension count (3 nuclear levels < 4).
6. Arbitrary SU(4) gate duration (adjacent-transition mesh, depth 4 with parallel tones) vs the
   measured room-temperature coherence times.

Output: results/rt_ququart/spin_model.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys.island_swap import Eigen

OUT = Path("results/rt_ququart")
B0 = q.field_for()


def endor_check() -> list[dict[str, float]]:
    rows = []
    for b_g in (3441.0, 3463.0):
        eg = Eigen(q.Quartet(b0_t=b_g * 1e-4, theta=0.0))
        for ln in q.lines(eg, 1e-9, 1e5):
            if ln.kind == "nmr" and ln.rf > 1e6:
                rows.append({"field_G": b_g, "ms": ln.ms[0], "f_MHz": ln.f_hz / 1e6,
                             "mi": f"{ln.mi[1]:+.0f}->{ln.mi[0]:+.0f}"})
    return rows


def crowding_scan(isotope: str) -> list[dict[str, float]]:
    out = []
    for th in np.arange(0.0, 90.01, 1.0):
        for ph in (0.0, 90.0):
            eg = Eigen(q.Quartet(isotope=isotope, b0_t=B0, theta=math.radians(th),
                                 phi=math.radians(ph)))
            rows = q.crowding(eg)
            out.append({"theta_deg": float(th), "phi_deg": ph,
                        "min_nearest_MHz": min(r["nearest_MHz"] for r in rows),
                        "max_pi_us": max(r["pi_length_us"] for r in rows),
                        "median_pi_us": float(np.median([r["pi_length_us"] for r in rows]))})
    return out


def exact_pulses() -> list[dict[str, object]]:
    out = []
    for iso, th in (("14N", 0.0), ("14N", 20.0), ("14N", 54.74), ("15N", 0.0), ("15N", 20.0)):
        eg = Eigen(q.Quartet(isotope=iso, b0_t=B0, theta=math.radians(th)))
        rows = {r["line"]: r for r in q.crowding(eg)}
        allowed = [ln for ln in q.lines(eg) if ln.kind == "allowed"]
        worst = max(allowed, key=lambda ln: rows[ln.label()]["pi_length_us"])
        design = rows[worst.label()]["pi_length_us"] * 1e-6
        for scale in (0.5, 1.0):
            length = max(design * scale, 0.05e-6)
            r = q.pi_pulse_error(eg, worst, length, steps=2000)
            # population leaving the target nuclear manifold, from a state in the manifold
            from alphaqchip.realphys.island_swap import mw_pulse_gaussian
            u = mw_pulse_gaussian(eg, worst.f_hz, area=0.5 / worst.sx, length=length,
                                  steps=2000)
            mi_t = worst.mi[0]
            inside = np.abs(np.round(2 * eg.mi) / 2 - mi_t) < 0.25
            leak = max(float(np.sum(np.abs(u[~inside, k]) ** 2))
                       for k in np.flatnonzero(inside))
            out.append({"isotope": iso, "theta_deg": th, "line": worst.label(),
                        "length_us": length * 1e6, "first_order_design_us": design * 1e6,
                        "infidelity_12_level": r["infidelity"],
                        "transfer_error": r["transfer_error"],
                        "max_leak_out_of_manifold": leak})
    return out


def controllability() -> dict[str, object]:
    eg = Eigen(q.Quartet(b0_t=B0, theta=math.radians(20.0)))
    return {"four_level_single_carrier": {
                "D'=17.17 MHz": q.four_level_algebra(17.17e6, 0.3e6),
                "D'=0 (magic angle / pristine N@C60)": q.four_level_algebra(0.0, 0.3e6),
                "su(4) dimension": 15, "su(2) dimension": 3},
            "twelve_level_theta_20deg": q.control_sets(eg),
            "reference_dimensions": {"3 x su(4) + 3 phases": 48, "u(12)": 144}}


def nuclear_memory() -> dict[str, object]:
    eg = Eigen(q.Quartet(b0_t=B0, theta=0.0))
    nmr = [ln for ln in q.lines(eg, 1e-9, 1e5) if ln.kind == "nmr" and ln.rf > 1e6]
    rows = []
    for b1 in (1e-3, 3e-3, 10e-3):
        for ln in nmr:
            rabi = ln.rf * b1  # rotating-wave Rabi frequency of a linear rf field (Hz)
            rows.append({"rf_mT": b1 * 1e3, "ms": ln.ms[0], "f_MHz": ln.f_hz / 1e6,
                         "pi_us": 1e6 / (2 * rabi)})
    return {"rf_pi_times": rows, "electron_T2_hahn_us": q.T2_HAHN_RT * 1e6,
            "electron_T2_cpmg_us": q.T2_CPMG_RT * 1e6,
            "nuclear_levels": {"14N": 3, "15N": 2}, "ququart_levels": 4,
            "dimension_verdict": "a 3-level 14N (or 2-level 15N) nucleus cannot hold an "
                                 "arbitrary 4-level state; at most a qutrit (qubit) subspace"}


def su4_gate_budget(scan: list[dict[str, float]]) -> list[dict[str, float]]:
    """Adjacent-transition decomposition of an arbitrary SU(4): 6 two-level rotations (Reck /
    Clements), executable as 4 layers when disjoint pairs run in parallel (multi-tone).
    Each layer lasts one selective pulse of the orientation's worst-case length."""
    out = []
    for th in (0.0, 20.0, 40.0, 70.0):
        row = next(r for r in scan if r["theta_deg"] == th and r["phi_deg"] == 0.0)
        layer = row["max_pi_us"] * 1e-6
        t_gate = 4 * layer
        out.append({"theta_deg": th, "layer_us": layer * 1e6, "su4_gate_us": t_gate * 1e6,
                    "t_over_T2_hahn": t_gate / q.T2_HAHN_RT,
                    "t_over_T2_TQ": t_gate / q.T2_TQ_RT,
                    "t_over_T2_cpmg": t_gate / q.T2_CPMG_RT})
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    scan14 = crowding_scan("14N")
    scan15 = crowding_scan("15N")
    best14 = min((r for r in scan14), key=lambda r: r["max_pi_us"])
    best15 = min((r for r in scan15), key=lambda r: r["max_pi_us"])
    res = {
        "field_T": B0, "frequency_GHz": q.X_BAND_HZ / 1e9,
        "inputs": {"g": q.G_MEAS, "D_MHz": q.D_MEAS / 1e6, "E_MHz": q.E_MEAS / 1e6,
                   "A14_MHz": 15.86, "A15_MHz_moment_ratio": -22.25,
                   "source": "Chen et al., ChemRxiv 2026, doi 10.26434/chemrxiv.15006604/v1"},
        "endor_check": endor_check(),
        "endor_measured_MHz": {"+1/2": 6.8, "-1/2": 9.0, "+3/2": 22.8, "-3/2": 24.9},
        "crowding_14N": scan14, "crowding_15N": scan15,
        "best_orientation": {"14N": best14, "15N": best15},
        "exact_pulses": exact_pulses(),
        "controllability": controllability(),
        "nuclear_memory": nuclear_memory(),
        "su4_gate_budget_14N": su4_gate_budget(scan14),
        "coherence_order_scaling": q.order_scaling(),
        "coherence_table": q.coherence_table(),
        "t1_floor": {m: {f"T1={t1 * 1e6:.0f}us": q.t1_floor(m, t1) for t1 in q.T1_RT_RANGE}
                     for m in ("rank1", "rank2")},
    }
    (OUT / "spin_model.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: res[k] for k in ("best_orientation", "controllability",
                                          "su4_gate_budget_14N", "coherence_order_scaling")},
                     indent=1, default=float))
    for r in res["exact_pulses"]:
        print(r)
    for r in res["endor_check"]:
        print(r)


if __name__ == "__main__":
    main()
