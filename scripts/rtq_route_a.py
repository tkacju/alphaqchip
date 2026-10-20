#!/usr/bin/env python
"""Room-temperature ququart study, loops 3-4: route A (fullerene-NV hybrid).

    PYTHONPATH=src python scripts/rtq_route_a.py

Calculations:
1. Geometry: the pumping (double-flip) and readout (secular) couplings vs NV-molecule distance
   and angle.
2. The nine matching fields (three steps x three 14N manifolds), the field and temperature
   stability they need, and nuclear-flip leakage per transfer.
3. Pumping steady state and time vs NV polarisation, optical backaction, fullerene and NV T2*,
   T1, distance and nuclear-manifold strategy.
4. The optical photon budget per reset and per readout, and what it implies for
   scrambling/destruction.
5. Four-outcome readout: confusion matrices for literature-component and target scenarios,
   and the one-at-a-time sensitivity of the assignment fidelity.

Output: results/rt_ququart/route_a.json
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys import ququart_nv as nv

OUT = Path("results/rt_ququart")
GAMMA_SUM_HZ_PER_T = (q.G_MEAS + nv.G_NV) * nv.MU_B_OVER_H  # d(nu_F - nu_NV)/dB


def geometry() -> dict[str, Any]:
    rows = []
    for r in (3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        for th in np.arange(0.0, 90.1, 7.5):
            h = nv.Hybrid(r_nm=r, theta_r=math.radians(th))
            b = h.matching_field(2, 1.0)
            c = h.couplings(b, 2, 1.0)
            shifts = c["nv_shift_per_level_hz"]
            rows.append({"r_nm": r, "theta_r_deg": float(th), "pump_mid_hz": c["pump_hz"],
                         "pump_outer_hz": h.couplings(h.matching_field(3, 1.0), 3, 1.0)[
                             "pump_hz"],
                         "readout_shift_per_level_hz": abs(shifts[1] - shifts[0])})
    return {"rows": rows,
            "note": "pump element ~ (3/4) J sin^2(theta_r) x sqrt2 x {sqrt3, 2, sqrt3}; "
                    "readout splitting ~ J |1 - 3 cos^2(theta_r)|; both vanish or are reduced "
                    "for r along B0 (pump) or at 54.7 deg (readout)"}


def matching() -> dict[str, Any]:
    out = []
    for th_f in (0.0, 20.0, 70.0):
        h = nv.Hybrid(theta_f=math.radians(th_f))
        for mi in (-1.0, 0.0, 1.0):
            for j in (3, 2, 1):
                b = h.matching_field(j, mi)
                g = h.couplings(b, j, mi)["pump_hz"]
                out.append({"theta_f_deg": th_f, "mI": mi, "j": j, "B_mT": b * 1e3,
                            "pump_hz": g,
                            "field_tolerance_uT": g / GAMMA_SUM_HZ_PER_T * 1e6,
                            "temperature_tolerance_K": g / abs(nv.DD_NV_DT)})
    # leakage to other nuclear manifolds: off-resonant matrix elements at the crossing
    h = nv.Hybrid()
    b = h.matching_field(2, 0.0)
    eg = h.fullerene(b)
    o = q.Quartet().ops()
    sm = np.asarray(eg.v.conj().T @ (o["Sx"] - 1j * o["Sy"]) @ eg.v)
    a = h.level(eg, 2, 0.0)
    main = abs(sm[h.level(eg, 1, 0.0), a])
    leaks = []
    for mi2 in (-1.0, 1.0):
        el = abs(sm[h.level(eg, 1, mi2), a])
        det = (eg.w[a] - eg.w[h.level(eg, 1, mi2)]) - (eg.w[a] - eg.w[h.level(eg, 1, 0.0)])
        g_main = h.couplings(b, 2, 0.0)["pump_hz"]
        g_leak = g_main * el / main
        leaks.append({"to_mI": mi2, "relative_element": el / main, "detuning_MHz": det / 1e6,
                      "max_transfer_per_step": 4 * g_leak**2 / (4 * g_leak**2 + det**2)})
    return {"conditions": out, "nuclear_leakage_at_51mT": leaks}


def pump_interleaved(spec: nv.PumpSpec, g: dict[int, float], manifolds: int,
                     rounds: int = 200) -> dict[str, Any]:
    """One manifold's view when all manifolds are pumped in turn: its three steps, then the
    other manifolds' steps as idle time with laser resets (relaxation + scrambling)."""
    mats = {j: nv.step_matrix(spec, j, g[j]) for j in (3, 2, 1)}
    t_step = sum(m[1] for m in mats.values()) / 3
    idle_spec = replace(spec, t_int_s=t_step - spec.t_reset_s - spec.t_field_s)
    # an idle step = a step with no exchange: build it from a step with zero coupling time
    w = q.rate_matrix(spec.relax_model)
    w *= (1.0 / spec.t1_s) / q.slowest_rate(w)
    gen = w.T - np.diag(w.sum(axis=1))
    ev, vec = np.linalg.eig(gen * t_step)
    relax = np.real(vec @ np.diag(np.exp(ev)) @ np.linalg.inv(vec))
    scr = (1 - spec.p_scramble) * np.eye(4) + spec.p_scramble * np.full((4, 4), 0.25)
    idle = relax @ scr
    del idle_spec
    p = np.full(4, 0.25)
    for _ in range(rounds):
        for j in (3, 2, 1):
            p = mats[j][0] @ p
        for _ in range(3 * (manifolds - 1)):
            p = idle @ p
    return {"P0_steady": float(p[0]), "t_round_us": 3 * manifolds * t_step * 1e6}


def pumping() -> dict[str, Any]:
    base = nv.PumpSpec()
    res: dict[str, Any] = {"base_spec": asdict(base)}

    def gset(r_nm: float = 6.0, mi: float = 1.0) -> dict[int, float]:
        h = nv.Hybrid(r_nm=r_nm)
        return {j: h.couplings(h.matching_field(j, mi), j, mi)["pump_hz"] for j in (3, 2, 1)}

    g6 = gset()
    res["couplings_6nm_hz"] = g6
    res["ideal_reverse_pumping_limit"] = {f"{p0:.2f}": nv.ideal_steady_state(p0).tolist()
                                         for p0 in (0.7, 0.8, 0.85, 0.9, 0.95, 0.99, 1.0)}
    scan_p0 = []
    for p0 in np.linspace(0.70, 1.0, 13):
        for scr in (0.0, 0.01, 0.03, 0.1, 0.3):
            r = nv.pump(replace(base, p0=float(p0), p_scramble=scr), g6)
            scan_p0.append({"p0": float(p0), "p_scramble": scr, "P0": r["P0_steady"],
                            "t90_us": r["t_90pc_us"]})
    res["scan_p0_scramble"] = scan_p0
    sens = []
    variants = {
        "base (p0 0.85, T1 174 us, T2* 2/2 us, 6 nm)": base,
        "T1 273 us": replace(base, t1_s=273e-6),
        "rank-2 relaxation model": replace(base, relax_model="rank2"),
        "fullerene T2* 0.5 us": replace(base, t2star_f_s=0.5e-6),
        "NV T2* 0.5 us": replace(base, t2star_a_s=0.5e-6),
        "field step 10 us per condition": replace(base, t_field_s=10e-6),
        "resonance mismatch 0.3 MHz": replace(base, field_error_hz=0.3e6),
        "exchange time 3x pi time": replace(base, t_int_s=3 / (4 * g6[2])),
    }
    for name, spec in variants.items():
        r = nv.pump(spec, g6)
        sens.append({"variant": name, "P0": r["P0_steady"], "t90_us": r["t_90pc_us"],
                     "t_round_us": r["t_round_us"]})
    for r_nm in (4.0, 8.0, 10.0):
        r = nv.pump(base, gset(r_nm))
        sens.append({"variant": f"distance {r_nm:.0f} nm", "P0": r["P0_steady"],
                     "t90_us": r["t_90pc_us"], "t_round_us": r["t_round_us"]})
    res["sensitivity"] = sens
    # nuclear-manifold strategies (14N unpolarised at 295 K: 1/3 each)
    one = nv.pump(base, g6)
    all9 = pump_interleaved(base, g6, manifolds=3)
    res["nuclear_strategies"] = {
        "pump one manifold": {"P(target manifold, j=0)": one["P0_steady"] / 3,
                              "round_us": one["t_round_us"],
                              "note": "2/3 of shots start outside the target manifold "
                                      "unless the nucleus is heralded"},
        "pump all nine conditions": {"P(j=0, any manifold)": all9["P0_steady"],
                                     "round_us": all9["t_round_us"],
                                     "with 3 % scramble per reset": pump_interleaved(
                                         replace(base, p_scramble=0.03), g6, 3)["P0_steady"],
                                     "note": "every later gate must be multiplexed over three "
                                             "manifolds (three tones per transition) or the "
                                             "manifold must be read out first"},
        "15N-labelled derivative": {"manifolds": 2,
                                    "note": "two manifolds: 6 conditions; 1/2 per manifold"}}
    return res


def photon_budget() -> dict[str, Any]:
    rows = []
    for n_nv in (5.0, 20.0, 100.0):
        for eps in (500.0, 940.0, 2000.0):
            n_f = nv.fullerene_photons_per_reset(n_nv, eps)
            for p_ph in (1e-3, 1e-2, 0.1, 1.0):
                rows.append({"n_nv_per_reset": n_nv, "eps_M_cm": eps, "n_f_per_reset": n_f,
                             "p_scramble_per_photon": p_ph,
                             "p_scramble_per_reset": nv.scramble_probability(n_f, p_ph)})
    # photons absorbed by the fullerene during one nuclear repetitive readout (120 ms) at a
    # typical NV excitation intensity of ~0.1-1 I_sat (I_sat ~ 1 MW/cm^2 at 532 nm, [I])
    sigma_f = 1000 * math.log(10) * nv.EPS_C60_532 / 6.02214076e23
    flux_sat = 1e6 / (6.62607015e-34 * 2.998e8 / 532e-9)  # photons / cm^2 / s at 1 MW/cm^2
    readout = {f"{frac:g} I_sat": sigma_f * flux_sat * frac * 0.12 for frac in (0.1, 1.0)}
    return {"rows": rows, "sigma_nv_cm2": nv.SIGMA_NV_532,
            "sigma_f_cm2_at_eps940": sigma_f,
            "photons_absorbed_by_fullerene_per_120ms_readout": readout,
            "labels": "[I] illustrative: eps(532) of the derivative is not measured; 940 is C60 in "
                      "toluene from a secondary table; n_nv per reset depends on pulse design"}


def readout() -> dict[str, Any]:
    today = nv.ReadoutSpec()
    target = nv.ReadoutSpec(j_zz_hz=1.0e6, nv_prep_error=0.02, t2_nv_s=100e-6,
                            inversion_error=0.005, write_s=5e-6, write_error=0.005,
                            nuclear_readout_fidelity=0.99, t1_s=273e-6)
    out: dict[str, Any] = {}
    for name, spec in (("literature components", today), ("target", target)):
        c = nv.confusion_matrix(spec)
        out[name] = {"spec": asdict(spec), "confusion": c.tolist(),
                     "assignment_fidelity": float(np.trace(c) / 4),
                     "condition_number": float(np.linalg.cond(c)),
                     "time_s": nv.readout_time_s(spec)}
    sens = []
    for field in ("j_zz_hz", "nv_prep_error", "t2_nv_s", "inversion_error", "write_s",
                  "write_error", "nuclear_readout_fidelity", "t1_s"):
        spec = replace(target, **{field: getattr(today, field)})
        c = nv.confusion_matrix(spec)
        sens.append({"degraded_to_literature": field, "assignment_fidelity": float(
            np.trace(c) / 4)})
    out["one_at_a_time_from_target"] = sens
    # optical re-initialisation of the NV between the rounds (instead of a dark reset)
    for scr in (0.01, 0.1, 0.5):
        c = nv.confusion_matrix(replace(target, p_scramble_between=scr))
        sens.append({"degraded_to_literature": f"optical NV reset between rounds, "
                                               f"scramble {scr}",
                     "assignment_fidelity": float(np.trace(c) / 4)})
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    res = {"geometry": geometry(), "matching": matching(), "pumping": pumping(),
           "photon_budget": photon_budget(), "readout": readout()}
    (OUT / "route_a.json").write_text(json.dumps(res, indent=1, default=float))
    p = res["pumping"]
    for s in p["sensitivity"]:
        print(s)
    print(p["nuclear_strategies"])
    for k in ("literature components", "target"):
        r = res["readout"][k]
        print(k, "assignment", round(r["assignment_fidelity"], 3), "cond",
              round(r["condition_number"], 2), "time s", r["time_s"])
    for s in res["readout"]["one_at_a_time_from_target"]:
        print(s)
    print(res["matching"]["nuclear_leakage_at_51mT"])
    print(res["photon_budget"]["photons_absorbed_by_fullerene_per_120ms_readout"])
    tol = res["matching"]["conditions"][:3]
    print(tol)


if __name__ == "__main__":
    main()
