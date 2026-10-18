#!/usr/bin/env python
"""The 300 K NV-13C no-go re-run with ab initio hyperfine tensors and every lattice site
(replaces the point-dipole site table of Phases III-IV, which excluded r < 0.7 nm).

Steps:
1. site table from the DFT spin density (``alphaqchip.realphys.nv_sites``);
2. validation: DFT against the measured tensors (Felton 2009) and the point dipole against DFT
   by distance;
3. every C3v orbit with >= 2 sites to 2.5 nm: the Phase IV interaction bound and T1 floor at
   300 K (budget 2.5e-4 per gate);
4. for every orbit that passes the gate floor, the Phase III readout leakage of the pair at 0.5,
   1 and 3 T with the DFT tensors;
5. the 257-orbit data window re-evaluated with DFT tensors (A_zz 5-60 kHz, A_perp >= 5 kHz).

    PYTHONPATH=src python scripts/real_nv_nogo.py --tag c85_b3lyp_ideal
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.realphys import nv_sites as ns

DFT = Path("results/real_physics/nv_dft")
# rf Rabi bound of the Phase IV control analysis (docs/phase4/alternative_nv_control.md)
OMEGA_RF = 20e3
OUT = Path("results/real_physics/nv_nogo")
FIELDS = (0.5, 1.0, 3.0)


def validation(tag: str) -> dict[str, Any]:
    d = json.loads((DFT / f"{tag}.json").read_text())
    v = d["validation"]
    pv = v["first_shell_13C_principal_MHz"]
    a_par, a_perp = pv[2], 0.5 * (pv[0] + pv[1])
    return {"method": d["method"], "cluster": d["cluster"],
            "first_shell_13C": {"dft_A_par_MHz": a_par, "dft_A_perp_MHz": a_perp,
                                "dft_A_iso_MHz": (a_par + 2 * a_perp) / 3,
                                "dft_b_MHz": (a_par - a_perp) / 3,
                                "measured_A_par_MHz": 198.2, "measured_A_perp_MHz": 120.8,
                                "measured_A_iso_MHz": (198.2 + 2 * 120.8) / 3,
                                "measured_b_MHz": (198.2 - 120.8) / 3},
            "N14": {"dft_A_par_MHz": v["N14_Azz_MHz"], "dft_A_perp_MHz": v["N14_Axx_MHz"],
                    "measured_A_par_MHz": -2.14, "measured_A_perp_MHz": -2.70},
            "converged": d["converged"], "s2": d["s2"]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--radius", type=float, default=2.5)
    ap.add_argument("--leak-r-max", type=float, default=2.5)
    args = ap.parse_args()
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    sites = ns.build_sites(DFT / f"{args.tag}.json", DFT / f"{args.tag}_spin_grid.npz",
                           args.radius)
    out: dict[str, Any] = {"tag": args.tag, "method": sites.method,
                           "contact_envelope": sites.contact_envelope,
                           "validation": validation(args.tag),
                           "n_sites": len(sites.r_nm()),
                           "n_dft_sites": int(np.sum(sites.source == "dft"))}
    # quadrature vs analytic dipolar check at DFT sites far from the spin density
    pde = ns.point_dipole_error(sites)
    out["point_dipole_error"] = pde
    rows = ns.orbit_rows(sites, args.radius)
    budget = ns.BUDGET
    for r in rows:
        for dq in (False, True):
            g = ns.gate_floor(r["a_zz_hz"], r["a_perp_hz"], 300.0, dq)
            key = "dq" if dq else "sq"
            r[f"t_min_{key}_s"] = g["t_min_s"]
            r[f"floor_{key}"] = g["floor"]
        r["passes_gate_floor"] = bool(min(r["floor_sq"], r["floor_dq"]) <= budget)
        r["in_phase3_window"] = bool(r["r_nm"] >= 0.7 and 5e3 <= abs(r["pd_a_zz_hz"]) <= 60e3
                                     and r["pd_a_perp_hz"] >= 5e3)
    print(f"orbits (size >= 2) within {args.radius} nm: {len(rows)}; pass the 300 K gate floor: "
          f"{sum(r['passes_gate_floor'] for r in rows)}", flush=True)
    # leakage for every orbit that passes the gate floor (and the window, for comparison)
    for r in rows:
        if not (r["passes_gate_floor"] or r["in_phase3_window"]) or not r["resolved"]:
            continue
        if r["r_nm"] > args.leak_r_max:
            continue
        i, j = r["sites"][0], r["sites"][1]
        for f in FIELDS:
            lk = ns.pair_leakage(sites, i, j, f)
            r[f"leak_{f:g}T"] = lk["leakage"]
            r[f"pair_loss_{f:g}T"] = 1 - lk["coherence"]
        r["passes_leakage_3T"] = bool(r["leak_3T"] <= budget)
        r["passes_all_300K"] = bool(r["passes_gate_floor"] and r["passes_leakage_3T"])
    out["orbits"] = rows
    # realistic control: the protected subspace must be rotated out and back by the transverse
    # hyperfine (A_perp) or the rf (Rabi <= OMEGA_RF, Phase IV's control bound); speed limit
    # t >= 1 / (4 (A_perp + OMEGA_RF))
    t1_300 = ns.gate_floor(1.0, 0.0, 300.0)["t1_s"]
    for r in rows:
        t_rc = 1.0 / (4.0 * (r["a_perp_hz"] + OMEGA_RF))
        r["t_min_realistic_s"] = max(t_rc, r["t_min_sq_s"])
        r["floor_realistic"] = ns.nc4.t1_floor(r["t_min_realistic_s"], t1_300)
    gate_ok = [r for r in rows if r["passes_gate_floor"]]
    out["summary"] = {
        "orbits": len(rows),
        "orbits_r_lt_0p7nm": sum(r["r_nm"] < 0.7 for r in rows),
        "pass_gate_floor_300K": len(gate_ok),
        "pass_gate_floor_and_leakage_0p5T": sum(r.get("leak_0.5T", 1) <= budget for r in gate_ok),
        "pass_gate_floor_and_leakage_1T": sum(r.get("leak_1T", 1) <= budget for r in gate_ok),
        "pass_gate_floor_and_leakage_3T": sum(r.get("leak_3T", 1) <= budget for r in gate_ok),
        "min_leak_3T_among_gate_ok": min((r["leak_3T"] for r in gate_ok if "leak_3T" in r),
                                         default=None),
        "window_orbits": sum(r["in_phase3_window"] for r in rows),
        "window_pass_gate_floor": sum(r["in_phase3_window"] and r["passes_gate_floor"]
                                      for r in rows),
        "near_orbits_resolved": sum(r["r_nm"] < 0.7 and r["resolved"] for r in rows),
        "near_orbits_unresolved": sum(r["r_nm"] < 0.7 and not r["resolved"] for r in rows),
        "gate_ok_resolved": sum(r["passes_gate_floor"] and r["resolved"] for r in rows),
        "gate_ok_unresolved": sum(r["passes_gate_floor"] and not r["resolved"] for r in rows),
        "pass_realistic_floor": sum(r["floor_realistic"] <= budget for r in rows),
        "omega_rf_hz": OMEGA_RF,
    }
    # the E1 register (Phase III-IV orbit 1478): DFT vs point dipole
    from alphaqchip.phase3 import lattice_pairs as lp

    tab = lp.site_table(2.5, 0.7)
    ob = {x["orbit"]: x for x in lp.orbit_summary(tab)}[1478]
    e1 = []
    for sidx in ob["sites"][:2]:
        p = tab.positions_nm[sidx]
        k = int(np.argmin(np.linalg.norm(sites.positions_nm - p, axis=1)))
        t = sites.tensors_hz[k]
        pd = sites.point_dipole_hz[k]
        e1.append({"r_nm": float(np.linalg.norm(p)), "dft_a_zz_hz": float(t[2, 2]),
                   "dft_a_perp_hz": float(np.hypot(t[2, 0], t[2, 1])),
                   "pd_a_zz_hz": float(pd[2, 2]),
                   "pd_a_perp_hz": float(np.hypot(pd[2, 0], pd[2, 1])),
                   "source": str(sites.source[k]),
                   "contact_bound_hz": float(sites.contact_bound_hz()[k])})
    out["e1_register_orbit_1478"] = e1
    print("E1 register:", json.dumps(e1, indent=1))
    out["realistic_control"] = {
        "omega_rf_hz": OMEGA_RF,
        "speed_limit": "t >= 1 / (4 (A_perp + Omega_rf)): the protected subspace must be "
                       "rotated out and back by the transverse hyperfine or the rf",
        "a_perp_needed_hz": next(a for a in np.logspace(3, 7, 4001)
                                 if ns.nc4.t1_floor(1 / (4 * (a + OMEGA_RF)), t1_300) <= budget)}
    out["seconds"] = time.time() - t0
    (OUT / f"nogo_{args.tag}.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out["summary"], indent=1, default=float))
    print(json.dumps(out["validation"], indent=1, default=float))


if __name__ == "__main__":
    main()
