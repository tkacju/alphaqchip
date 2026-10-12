"""Phase III A3: validate the explicit optical-cycle model (alphaqchip.phase3.nv_optics) against
the measured NV numbers in the evidence base, and calibrate what is not measured.

**Checks** (measured value; what the model must do):
1. **NV- steady state** 0.753 (Hopper 2020): enforced by construction (sigma_rec). Reported,
   not counted as a validation.
2. **Spin polarisation** under green light: reported against the usual 0.8-0.9 (not in the
   evidence base as a single value; context only).
3. **Maurer 2012, dark T2*** of a 2.66 kHz 13C = 8.2 +- 1.3 ms with T1e = 7.5 ms, for both T1
   conventions (1/(3 Omega), 1/(2 Omega)).
4. **Maurer 2012, illuminated T2*** = 0.53 +- 0.14 s at 10 mW. This is the CALIBRATION point:
   the excitation rate k(10 mW) is solved for, at each assumed NV0 spin-flip rate and
   ionisation ratio. The power scaling (T2* about linear in intensity, as reported) is then a
   check.
5. **Unden 2016:** coherence ~0.95 of a 50 kHz near-axial 13C after > 20 one-microsecond
   resets: a check at readout powers.
6. **Dréau 2013:** QND survival of the 258 kHz readout 13C at 0.161 T, nuclear T1 under readout
   2.4 / 1.5 s with 6 us repetitions (4 us MW + 300 ns laser). A_perp of that nucleus is not
   reported, so the check returns the A_perp range consistent with it (a plausibility test).

Output: docs/phase3/data/optics_validation.json.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.phase3 import nv_optics as o

OUT = Path("docs/phase3/data")
MAURER_FIELD = o.Field(0.024442)
MAURER_NUC = o.Nucleus((0.0, 0.0, 1.7), tensor=((0, 0, 0), (0, 0, 0), (0, 0, 2.66e3)))


def coherence_vs_time(cyc: o.ChargeCycle, nuclei: list[o.Nucleus], fld: o.Field,
                      times: np.ndarray, laser: bool) -> np.ndarray:
    hs = o.level_hamiltonians(nuclei, fld, cyc)
    g = o.hybrid_generator(o.rate_matrix(cyc, laser=laser), hs)
    start = o.steady_state(o.rate_matrix(cyc, laser=laser)) if laser else o.ground_start()
    w, v = np.linalg.eig(g)
    vinv = np.linalg.inv(v)
    out = []
    plus = 0.5 * np.ones((2, 2), dtype=complex)
    x0 = o.stack(plus, start)
    c0 = vinv @ x0
    for t in times:
        x = v @ (np.exp(w * t) * c0)
        rho = o.unstack(x, 2)
        out.append(2 * abs(rho[0, 1]))
    return np.asarray(out)


def one_over_e(times: np.ndarray, y: np.ndarray) -> float:
    target = math.exp(-1)
    for k in range(1, len(times)):
        if y[k] < target <= y[k - 1]:
            f = (math.log(y[k - 1]) - math.log(target)) / (math.log(y[k - 1]) - math.log(y[k]))
            return float(times[k - 1] + f * (times[k] - times[k - 1]))
    return math.inf


def maurer_dark() -> dict[str, Any]:
    times = np.linspace(0, 40e-3, 401)
    out = {}
    for label, t1 in (("T1e = 1/(3 Omega) = 7.5 ms", 7.5e-3),
                      ("T1e = 1/(2 Omega) = 7.5 ms", 7.5e-3 * 2 / 3)):
        cyc = o.ChargeCycle(t1=t1)
        y = coherence_vs_time(cyc, [MAURER_NUC], MAURER_FIELD, times, laser=False)
        out[label] = one_over_e(times, y)
    return {"measured_s": [8.2e-3, 1.3e-3], "model_s": out}


def illuminated_t2(cyc: o.ChargeCycle) -> float:
    times = np.logspace(-4, 1, 120)
    y = coherence_vs_time(cyc, [MAURER_NUC], MAURER_FIELD, times, laser=True)
    return one_over_e(times, y)


def calibrate_k(base: o.ChargeCycle, target: float = 0.53) -> dict[str, Any]:
    """Excitation rate at which the illuminated T2* equals the 10 mW measurement (bisection in
    log k; T2* rises with k in the motional-narrowing regime)."""
    lo, hi = 1e6, 1e11
    t_lo = illuminated_t2(replace(base, excitation=lo))
    t_hi = illuminated_t2(replace(base, excitation=hi))
    if not (t_lo < target < t_hi):
        return {"ok": False, "t2_at_1e6": t_lo, "t2_at_1e11": t_hi}
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        if illuminated_t2(replace(base, excitation=mid)) < target:
            lo = mid
        else:
            hi = mid
    k = math.sqrt(lo * hi)
    scaling = {f"{f:g}x": illuminated_t2(replace(base, excitation=k * f)) for f in (0.25, 0.5, 2)}
    return {"ok": True, "k_10mW_per_s": k, "k_over_saturation": k * o.TAU_ES0,
            "t2_scaling_s": scaling, "nv0_fraction": 1 - o.nv_minus_fraction(replace(base,
                                                                                  excitation=k))}


def unden(cyc: o.ChargeCycle) -> dict[str, float]:
    """50 kHz near-axial 13C, 20 one-microsecond resets after a prepared |0> or |-1>."""
    nuc = o.Nucleus((0.0, 0.0, 0.9), tensor=((0, 0, 0), (0, 0, 0), (0, 0, 50e3)))
    hs = o.level_hamiltonians([nuc], o.Field(0.05), cyc)
    g_on = o.hybrid_generator(o.rate_matrix(cyc, laser=True), hs)
    from scipy.linalg import expm

    prop = np.linalg.matrix_power(expm(g_on * 1e-6), 20)
    coh = []
    for start in (o.ground_start(1.0), o.ground_start(0.0)):
        chan = o.nuclear_channel(prop, 2, start)
        coh.append(o.single_metrics(chan)["coherence"])
    return {"coherence_from_0": coh[0], "coherence_from_-1": coh[1], "mean": float(np.mean(coh)),
            "measured": 0.95}


def dreau(cyc: o.ChargeCycle) -> dict[str, Any]:
    """Population flip per 6 us repetition of the 258 kHz readout 13C, vs A_perp."""
    rows = []
    blk = o.ReadoutBlock(repetitions=1, t_laser=0.3e-6, t_wait=1.7e-6, t_mw=4e-6)
    for a_perp in (0.0, 30e3, 100e3, 200e3, 300e3):
        nuc = o.Nucleus((0.0, 0.0, 0.5), tensor=((0, 0, 0), (0, 0, 0), (a_perp, 0, 258e3)))
        r = {}
        for flips in (True, False):
            hs = o.level_hamiltonians([nuc], o.Field(0.161), cyc)
            prop = o.block_propagator(cyc, hs, replace(blk, flips=flips))
            chan = o.nuclear_channel(prop, 2, o.ground_start())
            p = o.single_metrics(chan)["flip"]
            r["flip" if flips else "no_flip"] = 6e-6 / p if p > 0 else math.inf
        rows.append({"a_perp_hz": a_perp, "T1n_s": r})
    return {"measured_T1n_s": [2.4, 1.5], "rows": rows}


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    out: dict[str, Any] = {}
    base = o.ChargeCycle()
    p = o.steady_state(o.rate_matrix(base, True))
    out["steady_state_50_per_us"] = {"nv_minus": float(p[:7].sum()),
                                     "ms0_polarisation": float(p[0] / p[:3].sum()),
                                     "sigma_rec": base.rec()}
    out["maurer_dark"] = maurer_dark()
    print("dark", out["maurer_dark"], flush=True)
    cal = {}
    for k_flip0 in (1e7, 1e8, 1e9, 1e10):
        for sigma_ion in (5e-4, 2e-3, 1e-2):
            key = f"k_flip0={k_flip0:g}, sigma_ion={sigma_ion:g}"
            cal[key] = calibrate_k(replace(base, k_flip0=k_flip0, sigma_ion=sigma_ion))
            print(key, {k: v for k, v in cal[key].items() if k != "t2_scaling_s"}, flush=True)
    out["maurer_illuminated_calibration"] = {"measured_s": [0.53, 0.14], "cases": cal}
    out["unden"] = {f"{k / 1e6:g}/us": unden(replace(base, excitation=k))
                    for k in (10e6, 50e6, 200e6)}
    print("unden", out["unden"], flush=True)
    out["dreau"] = dreau(base)
    print("dreau", out["dreau"], flush=True)
    out["runtime_s"] = time.time() - t0
    (OUT / "optics_validation.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
