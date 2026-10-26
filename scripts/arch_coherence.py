"""Architecture program, Phase 2: the coherence opportunity of N@C60-C9H8O.

1. **Coherence-order analysis.** S_z-linear vs S_z^2 (ZFS-modulation) noise, from the measured
   single-, double- and triple-quantum T2 (:func:`alphaqchip.arch.noise.order_analysis`).
2. **Ornstein-Uhlenbeck bath fitted to the Hahn T2 and CPMG n^0.62.** It gives the rms noise and
   correlation time, plus the deuterated-bath prediction if the bath is 1H.
3. **CCE of the nuclear baths of a model solid** (:mod:`alphaqchip.arch.adduct`):
   - protonated (natural 1H), deuterated (99 % 2H), and 13C only;
   - three densities, two addend geometries;
   - convergence in r_bath and r_dipole;
   - Hahn and CPMG.

   The measured 7.63 us Hahn T2 tests whether the proton bath can be the limiting mechanism.

Output: docs/arch_program/data/coherence.json.

    PYTHONPATH=src python scripts/arch_coherence.py [--quick]
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.arch.adduct import model_solid
from alphaqchip.arch.noise import deuteration_scaling, fit_ou, order_analysis
from alphaqchip.spin.cce import CceSpec, CentralSpin, qubit_states, run_cce

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "arch_program" / "data"
FIELD_G = 3427.0
ISOTOPES = {
    "protonated": {"H": {"1H": 0.999885, "2H": 0.000115}, "C": {"13C": 0.0107},
                   "O": {"17O": 0.00038}},
    "deuterated": {"H": {"2H": 0.99, "1H": 0.01}, "C": {"13C": 0.0107}, "O": {"17O": 0.00038}},
    "13C_only": {"C": {"13C": 0.0107}},
}


def spec(a: float, bath: str, times_us: np.ndarray, *, r_bath: float = 25.0,
         r_dipole: float = 8.0, pulses: int = 1, seeds: tuple[int, ...] = (1, 2, 3),
         scale: float = 1.0, structure_seed: int = 1) -> CceSpec:
    mc = {15.1: 1.0, 16.0: 1.2, 18.0: 2.2}.get(a, 1.0)
    st = model_solid(a=a, seed=structure_seed, scale=scale, min_contact=mc)
    alpha, beta = qubit_states(1.5, 0.5, -0.5)
    center = CentralSpin(spin=1.5, g=2.00165, alpha=alpha, beta=beta, D_hz=17.17e6,
                         label="N@C60-C9H8O central transition")
    return CceSpec(structure=st, center=center, isotopes=ISOTOPES[bath],
                   field_gauss=(0.0, 0.0, FIELD_G),
                   times_ms=tuple(float(t) for t in times_us * 1e-3),
                   seeds=seeds, order=2, r_bath=r_bath, r_dipole=r_dipole,
                   supercell=max(80.0, 2.5 * r_bath), pulses=pulses)


def t2_us(res: Any) -> float:
    return float(res.t2_ms() * 1e3)


def run(label: str, sp: CceSpec, out: dict[str, Any]) -> float:
    t0 = time.time()
    res = run_cce(sp, timeout_s=7200.0)
    t2 = t2_us(res)
    out[label] = {"T2_us": t2, "bath_sizes": list(res.bath_sizes), "walltime_s": time.time() - t0,
                  "coherence": [float(x) for x in res.mean],
                  "times_us": [t * 1e3 for t in sp.times_ms]}
    print(f"{label:55s} T2 {t2:9.2f} us  bath {res.bath_sizes[0]:5d}  ({time.time() - t0:.0f}s)",
          flush=True)
    return t2


def main() -> None:
    quick = "--quick" in sys.argv
    OUT.mkdir(parents=True, exist_ok=True)
    res: dict[str, Any] = {"order_analysis": order_analysis()}
    fit = fit_ou()
    res["ou_fit"] = {"b_rad_s": fit.b, "b_rms_kHz": fit.b / (2 * np.pi) / 1e3,
                     "tau_c_us": fit.tau_c * 1e6,
                     "T2_by_n_us": {n: v * 1e6 for n, v in fit.t2_by_n.items()},
                     "residual": fit.residual}
    d = deuteration_scaling(fit)
    res["deuteration_scaling_if_1H_bath"] = {"T2_hahn_us": d["T2_hahn_s"] * 1e6,
                                             "T2_cpmg16_us": d["T2_cpmg16_s"] * 1e6}
    print("order analysis p =", round(res["order_analysis"]["p_Sz_linear"], 3),
          "; OU:", {k: (round(v, 3) if isinstance(v, float) else v)
                    for k, v in res["ou_fit"].items()}, flush=True)
    cce: dict[str, Any] = {}
    t_h = np.linspace(0, 60, 31)  # us
    t_d = np.linspace(0, 600, 31)
    t_c = np.linspace(0, 3000, 31)
    # 1H, main geometry, convergence in r_bath and r_dipole
    base = {"a": 15.1, "bath": "protonated"}
    run("1H a15.1 r25 rd8 hahn", spec(15.1, "protonated", t_h), cce)
    if not quick:
        run("1H a15.1 r35 rd8 hahn", spec(15.1, "protonated", t_h, r_bath=35.0), cce)
        run("1H a15.1 r25 rd10 hahn", spec(15.1, "protonated", t_h, r_dipole=10.0), cce)
        run("1H a15.1 r25 rd6 hahn", spec(15.1, "protonated", t_h, r_dipole=6.0), cce)
        # density and addend geometry
        run("1H a16.0 hahn", spec(16.0, "protonated", t_h), cce)
        run("1H a18.0 hahn", spec(18.0, "protonated", t_h), cce)
        run("1H a15.1 addend x0.9 hahn", spec(15.1, "protonated", t_h, scale=0.9), cce)
        run("1H a15.1 addend x1.1 hahn", spec(15.1, "protonated", t_h, scale=1.1), cce)
        run("1H a15.1 structure seed 2 hahn", spec(15.1, "protonated", t_h, structure_seed=2), cce)
        # CPMG
        for n in (2, 4, 8, 16):
            run(f"1H a15.1 cpmg{n}", spec(15.1, "protonated", t_h * (n ** 0.7), pulses=n), cce)
        # deuterated and 13C-only
        run("2H a15.1 hahn", spec(15.1, "deuterated", t_d), cce)
        run("2H a15.1 cpmg16", spec(15.1, "deuterated", t_d * 4, pulses=16), cce)
        run("13C a15.1 hahn", spec(15.1, "13C_only", t_c), cce)
    res["cce"] = cce
    res["measured_us"] = {"hahn": 7.63, "cpmg_max": 38.2, "cpmg_exponent": 0.62}
    res["notes"] = {
        "model": ("fcc model solid of C60-C9H8O (no measured structure); 8 H per molecule; "
                  "density bracketed by a"),
        "base": base,
    }
    (OUT / ("coherence_quick.json" if quick else "coherence.json")).write_text(
        json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
