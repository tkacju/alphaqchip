"""Numerical benchmarks of the room-temperature models against independent solvers, analytical
limits and experiments (deliverable 3).

1. DD branch propagators (numpy) vs the full S = 1 (x) 13C evolution built with QuTiP.
2. Spectator dephasing from electron T1 during DD: full Lindblad (QuTiP Liouvillian, Omega and
   gamma) vs the event model of nv_rt_register.
3. Coherent vs Pauli-twirled errors: state-vector trajectories vs Stim, five-qubit code.
4. Readout back-action vs experiment: Unden et al. 2016 (coherence ~0.95 after > 20 resets of a
   50 kHz 13C).
5. Dark nuclear memory vs experiment: model rate 2 Omega vs Maurer et al. 2012 (T2* = 8.2 +- 1.3
   ms, A_par = 2.66 kHz).
6. Optical-cycle analytic characteristic function vs Gillespie Monte Carlo.
7. Relaxation model (Cambria 2023 fit) at 295 K vs the measured T1 (Jarmola 2012).

    PYTHONPATH=src python scripts/rt_validation.py
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

OUT = Path("results/rt_program")


def qutip_branches() -> dict[str, Any]:
    import qutip as qt

    from alphaqchip.spin.nv_dd_gates import dd_unit, design_crot, larmor_hz

    lar = larmor_hz(0.62)
    apar, aperp = 5.34e3, 10.43e3
    g = design_crot(0, [apar], [aperp], lar, order=1)
    sz = qt.jmat(1, "z")
    h = (
        2
        * math.pi
        * (
            lar * qt.tensor(qt.qeye(3), qt.sigmaz() / 2)
            + qt.tensor(sz, apar * qt.sigmaz() / 2 + aperp * qt.sigmax() / 2)
        )
    )
    p = np.zeros((3, 3), complex)
    p[0, 0] = p[1, 2] = p[2, 1] = 1
    pp = qt.tensor(qt.Qobj(p), qt.qeye(2))
    uo, um = (-1j * h * g.tau).expm(), (-1j * h * 2 * g.tau).expm()
    full = np.linalg.matrix_power((uo * pp * um * pp * uo).full(), g.units).reshape(3, 2, 3, 2)
    out = {"tau_s": g.tau, "units": g.units, "duration_s": g.duration}
    for name, branch, block in (("m0", 0, full[1, :, 1, :]), ("m-1", -1, full[2, :, 2, :])):
        mine = np.linalg.matrix_power(dd_unit(apar, aperp, lar, g.tau, branch), g.units)
        out[f"infidelity_{name}"] = float(1 - abs(np.trace(mine.conj().T @ block)) / 2)
    return out


def lindblad_spectator() -> list[dict[str, float]]:
    import qutip as qt

    from alphaqchip.qec.nv_rt_register import READOUT_DREAU, NVRTParams, ideal_register
    from alphaqchip.spin.nv_dd_gates import design_crot, larmor_hz

    lar = larmor_hz(0.62)
    g = design_crot(0, [5.34e3], [10.43e3], lar, order=1)
    prm = NVRTParams(ideal_register(5, 10e3), READOUT_DREAU, p_plus=0.0, p_minus=0.0)
    om, ga = prm.omega, prm.gamma

    def ket(m: int) -> Any:
        return qt.basis(3, {1: 0, 0: 1, -1: 2}[m])

    i2 = qt.qeye(2)
    c_ops = [
        math.sqrt(om) * qt.tensor(ket(a) * ket(b).dag(), i2)
        for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1))
    ]
    c_ops += [math.sqrt(ga) * qt.tensor(ket(a) * ket(b).dag(), i2) for a, b in ((-1, 1), (1, -1))]
    sp = 10e3
    h = (
        2
        * math.pi
        * (
            lar * qt.tensor(qt.qeye(3), qt.sigmaz() / 2)
            + qt.tensor(qt.jmat(1, "z"), sp * qt.sigmaz() / 2)
        )
    )
    p = np.zeros((3, 3), complex)
    p[0, 0] = p[1, 2] = p[2, 1] = 1
    pp = qt.tensor(qt.Qobj(p), i2)
    lv = qt.liouvillian(h, c_ops)
    e1, e2, ps = (lv * g.tau).expm(), (lv * 2 * g.tau).expm(), qt.to_super(pp)
    unit_s = (e1 * ps * e2 * ps * e1).full()
    uu = (
        (-1j * h * g.tau).expm() * pp * (-1j * h * 2 * g.tau).expm() * pp * (-1j * h * g.tau).expm()
    ).full()
    plus = (qt.basis(2, 0) + qt.basis(2, 1)).unit()
    rho0 = qt.tensor(ket(0) * ket(0).dag(), plus * plus.dag())
    rows = []
    rng = np.random.default_rng(0)
    for mult in (1, 4, 16):
        n = g.units * mult
        t = 4 * g.tau * n
        rho = qt.vector_to_operator(
            qt.Qobj(np.linalg.matrix_power(unit_s, n), dims=lv.dims) * qt.operator_to_vector(rho0)
        )
        u = qt.Qobj(np.linalg.matrix_power(uu, n), dims=pp.dims)
        rid = u * rho0 * u.dag()
        p_q = 1 - qt.fidelity(rho.ptrace(1), rid.ptrace(1)) ** 2
        nb = 400_000
        s = np.clip(t - rng.exponential(1 / (0.5 * (om + ga)), nb), 0, None)
        s = np.minimum(s, rng.exponential(1 / (om + ga), nb))
        p_m = float(np.mean(np.sin(3 * math.pi * sp * s / 2) ** 2))
        rows.append({"duration_s": t, "qutip_lindblad": float(p_q), "event_model": p_m})
    return rows


def coherent_vs_twirled() -> dict[str, Any]:
    from alphaqchip.qec.nv_rt_register import FIVE_QUBIT, NVRTParams, Readout, ideal_register
    from alphaqchip.qec.statevector import compare

    prm = NVRTParams(
        ideal_register(5, 10e3),
        Readout("bound_300_whatif", 0.0, 300, 6e-6),
        p_plus=0.0,
        p_minus=0.0,
    )
    out = compare(FIVE_QUBIT, prm, (1, 2), "x", shots=40_000)
    prm_r = NVRTParams(
        ideal_register(5, 10e3),
        Readout("bound_300_whatif", 0.0, 300, 6e-6),
        p_plus=0.08,
        p_minus=0.08,
    )
    out_r = compare(FIVE_QUBIT, prm_r, (1,), "x", shots=40_000)
    return {"bound_10kHz": out, "init_leak_0.08_10kHz": out_r}


def experiments() -> dict[str, Any]:
    from alphaqchip.qec.nv_rt_register import READOUT_DREAU, NVRTParams, ideal_register
    from alphaqchip.spin import nv_relaxation as rel
    from alphaqchip.spin.nv_photophysics import (
        OpticalCycle,
        dwell_phase_statistics,
        readout_coherence,
        unden_check,
    )

    unden = {f"{exc / 1e6:g}/us": unden_check(excitation=exc) for exc in (10e6, 50e6, 200e6)}
    cyc = OpticalCycle(excitation=50e6)
    _, mc_var = dwell_phase_statistics(cyc, 50e3, duration=1e-6, start=0, trajectories=40_000)
    exact = readout_coherence(cyc, 50e3, 1, 1e-6, flips=False)
    prm = NVRTParams(ideal_register(5, 10e3), READOUT_DREAU)
    t2_model = 1.0 / (2 * prm.omega)
    return {
        "unden_2016": unden,
        "gillespie_vs_exact_one_reset": {
            "mc_coherence": math.exp(-mc_var / 2),
            "exact_abs": abs(exact),
        },
        "maurer_2012_dark_T2star": {
            "measured_s": 8.2e-3,
            "measured_err_s": 1.3e-3,
            "model_1_over_2Omega_s": t2_model,
            "within_1p5_sigma": abs(t2_model - 8.2e-3) < 1.5 * 1.3e-3,
        },
        "cambria_fit_295K_T1_s": rel.t1(295.0),
        "jarmola_2012_T1_s": 6.0e-3,
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    res = {
        "qutip_branches": qutip_branches(),
        "lindblad_spectator": lindblad_spectator(),
        "experiments": experiments(),
        "coherent_vs_twirled": coherent_vs_twirled(),
    }
    (OUT / "validation.json").write_text(json.dumps(res, indent=1, default=float))
    print(
        json.dumps(
            {k: v for k, v in res.items() if k != "coherent_vs_twirled"}, indent=1, default=float
        )[:3000]
    )
    for k, v in res["coherent_vs_twirled"].items():
        for row in v["points"]:
            print(k, row["rounds"], {m: round(x["p"], 4) for m, x in row.items() if m != "rounds"})


if __name__ == "__main__":
    main()
