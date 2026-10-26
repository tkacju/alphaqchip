#!/usr/bin/env python
"""Room-temperature ququart study, loop 5: two dipolar-coupled N@C60-C9H8O ququarts.

    PYTHONPATH=src python scripts/rtq_pair.py

1. CZ_4 by free evolution under the full dipolar Hamiltonian, against distance, nuclear
   manifolds, orientation, and a 14N/15N heteropair: the error beyond the Ising picture.
2. The addressability window: the coupling must be large enough that the CZ_4 is short
   compared with T2. It must also be small enough that partner-dependent splittings (3 |J_zz|)
   stay inside the bandwidth of the local selective pulses (crowding from loop 1).
3. |Phi4> preparation from the physical density matrix:
   - thermal at 295 K, X band and W band;
   - pumped states with ground population P0;
   - local-gate and CZ_4 errors, echo dephasing with the measured order scaling, T1;
   - the fidelity witness (1/4, 1/2, 3/4);
   - the separable-ball distance.

Output: results/rt_ququart/pair.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys import ququart_pair as qp

OUT = Path("results/rt_ququart")
B0 = q.field_for()
TH = math.radians(20.0)


def heteropair_gate(r_nm: float) -> dict[str, Any]:
    """14N (m_I = +1) next to 15N (m_I = +1/2): different hyperfine constants."""
    import alphaqchip.realphys.ququart_pair as mod

    orig = mod.local_h

    def local_h_15(b0_t: float, theta: float, mi: float, phi: float = 0.0,
                   a_hz: float = qp.A14) -> np.ndarray:
        return orig(b0_t, theta, mi, phi, -22.25e6 if mi == 0.5 else a_hz)

    mod.local_h = local_h_15  # type: ignore[assignment]
    try:
        return qp.ising_gate(B0, (TH, 1.0), (TH, 0.5), r_nm, math.pi / 2)
    finally:
        mod.local_h = orig  # type: ignore[assignment]


def cz_scan() -> list[dict[str, Any]]:
    configs = {
        "14N same m_I, same orientation": ((TH, 1.0), (TH, 1.0)),
        "14N m_I +1 / -1": ((TH, 1.0), (TH, -1.0)),
        "14N same m_I, 20 / 70 deg": ((TH, 1.0), (math.radians(70.0), 1.0)),
    }
    rows = []
    for r in (1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        for name, (m1, m2) in configs.items():
            g = qp.ising_gate(B0, m1, m2, r, math.pi / 2)
            rows.append({"config": name, "r_nm": r, "J_zz_MHz": g["J_zz_hz"] / 1e6,
                         "t_gate_ns": g["t_gate_s"] * 1e9, "cz_error": g["infidelity_exact"],
                         "min_flipflop_detuning_MHz": g["min_flipflop_detuning_hz"] / 1e6,
                         "max_mixing": g["max_eigenstate_mixing"]})
        g = heteropair_gate(r)
        rows.append({"config": "14N / 15N heteropair", "r_nm": r,
                     "J_zz_MHz": g["J_zz_hz"] / 1e6, "t_gate_ns": g["t_gate_s"] * 1e9,
                     "cz_error": g["infidelity_exact"],
                     "min_flipflop_detuning_MHz": g["min_flipflop_detuning_hz"] / 1e6,
                     "max_mixing": g["max_eigenstate_mixing"]})
    return rows


def window(spin_model: dict[str, Any]) -> list[dict[str, Any]]:
    """J_min: a CZ_4 lasting at most eps * T2_gate. J_max: partner splitting 3|J| at most 10 %
    of the local selective-pulse bandwidth 1/L (L = loop-1 worst-case selective pi)."""
    best = spin_model["best_orientation"]
    rows = []
    for iso in ("14N", "15N"):
        length = best[iso]["max_pi_us"] * 1e-6
        j_max = 0.1 / (3 * length)
        for t2_name, t2 in (("Hahn 7.63 us", q.T2_HAHN_RT), ("CPMG 38.2 us", q.T2_CPMG_RT),
                            ("target 200 us", 200e-6)):
            for eps in (0.01, 0.05):
                j_min = 1 / (4 * eps * t2)
                rows.append({"isotope": iso, "selective_pi_us": length * 1e6,
                             "T2_gate": t2_name, "eps": eps, "J_min_MHz": j_min / 1e6,
                             "J_max_MHz": j_max / 1e6, "window_open": j_min < j_max,
                             "r_for_J_max_nm": (52.04e6 / j_max) ** (1 / 3)})
    return rows


def phi4_study(spin_model: dict[str, Any]) -> dict[str, Any]:
    g = qp.ising_gate(B0, (TH, 1.0), (TH, -1.0), 5.0, math.pi / 2)
    su4 = {iso: 4 * spin_model["best_orientation"][iso]["max_pi_us"] * 1e-6
           for iso in ("14N", "15N")}
    mean_order = (1 + 1 + 1 + 2 + 2 + 3) / 6

    def local_err(t_gate: float, t2: float) -> float:
        return 1 - math.exp(-t_gate * mean_order / t2)

    scenarios = {
        "RT today, 14N (Hahn T2, unprotected local gates)":
            (local_err(su4["14N"], q.T2_HAHN_RT), q.T2_HAHN_RT),
        "RT, 15N label (Hahn T2)": (local_err(su4["15N"], q.T2_HAHN_RT), q.T2_HAHN_RT),
        "RT, 15N + gates protected to CPMG T2": (local_err(su4["15N"], q.T2_CPMG_RT),
                                                 q.T2_CPMG_RT),
        "target: 15N, T2 200 us": (local_err(su4["15N"], 200e-6), 200e-6),
        "ideal gates, no decoherence": (0.0, 1e9),
    }
    rows = []
    for name, (le, t2) in scenarios.items():
        for p0 in (qp.thermal_ququart()[0], 0.5, 0.6, 0.7, 0.8, 0.866, 0.9, 0.95, 0.99, 1.0):
            r = qp.prepare_phi4(qp.diagonal_ququart(p0), qp.diagonal_ququart(p0), g["gate"],
                                g["t_gate_s"], t2, q.T1_RT_RANGE[0], local_error=le,
                                target_is_cz4=g["target_is_cz4"])
            rows.append({"scenario": name, "local_gate_error": le, "P0": float(p0),
                         "F": r["F"], "entangled": r["entangled"],
                         "certified_4d": r["certified_4d"]})
    # physical thermal states and the separable ball
    ball = []
    for f_hz, label in ((9.6e9, "X band 9.6 GHz"), (94e9, "W band 94 GHz"),
                        (263e9, "263 GHz")):
        for t in (295.0, 77.0, 4.0):
            p = qp.thermal_ququart(f_hz, t)
            rho = np.kron(np.diag(p), np.diag(p)).astype(np.complex128)
            ball.append({"band": label, "T_K": t, "P(m=-3/2)": float(p[0]),
                         "hs_distance": qp.hs_distance_to_mixed(rho),
                         "inside_separable_ball": qp.hs_distance_to_mixed(rho)
                         <= qp.SEPARABLE_RADIUS_16, "F_max_any_unitary": float(p[0] ** 2)})
    p0_exit = next(p0 for p0 in np.linspace(0.25, 1.0, 3001)
                   if qp.hs_distance_to_mixed(np.kron(np.diag(qp.diagonal_ququart(p0)),
                                                      np.diag(qp.diagonal_ququart(p0))
                                                      ).astype(np.complex128))
                   > qp.SEPARABLE_RADIUS_16)
    return {"gate": {"r_nm": 5.0, "config": "14N m_I +1 / -1, 20 deg, r perp B0",
                     "J_zz_MHz": g["J_zz_hz"] / 1e6, "t_gate_ns": g["t_gate_s"] * 1e9,
                     "cz_error": g["infidelity_exact"]},
            "su4_local_gate_us": {k: v * 1e6 for k, v in su4.items()},
            "rows": rows, "thermal_ball": ball,
            "separable_radius": qp.SEPARABLE_RADIUS_16,
            "P0_to_leave_ball": float(p0_exit),
            "witness": "F = <Phi4|rho|Phi4>: > 1/4 entangled; > k/4 Schmidt number > k; "
                       "> 3/4 genuinely 4-dimensional (Bavaresco et al. 2018: two local "
                       "bases suffice for the estimate)"}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    spin = json.loads((OUT / "spin_model.json").read_text())
    res = {"cz_scan": cz_scan(), "window": window(spin), "phi4": phi4_study(spin)}
    (OUT / "pair.json").write_text(json.dumps(res, indent=1, default=float))
    for r in res["cz_scan"]:
        if r["r_nm"] in (2.0, 3.0, 5.0, 8.0):
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    for r in res["window"]:
        print(r)
    for r in res["phi4"]["rows"]:
        if r["P0"] in (0.5, 0.9, 0.99, 1.0):
            print(r)
    for r in res["phi4"]["thermal_ball"]:
        print(r)
    print("P0 to leave the separable ball:", res["phi4"]["P0_to_leave_ball"])


if __name__ == "__main__":
    main()
