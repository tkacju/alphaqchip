"""Phase II no-go audit, item 1: is "nuclear T2 <= electron T1" a theorem? Coupled
electron-nuclear Lindblad simulations (alphaqchip.phase2.en_memory).

**Cases:**
- **A. N@C60-C9H8O** (S = 3/2, D' = 17.17 MHz aligned) with 15N (|A| = 22.25 MHz, declared
  transfer) or 14N (A = 15.86 MHz):
  - temperatures: 295 K (T1 = 174 us) and 5 K (0.34 s);
  - relaxation: Delta m = +-1 only, or with Delta m = +-2 at half the rate;
  - protocols: passive in |+1/2> or |+3/2>, nuclear echo, heralded, and driven (spin-locked
    electron, Omega = 30-1000 MHz, with quasi-static detuning of the measured bath rms).
- **B. PL6 in 4H-SiC** (S = 1, D = 1351 MHz, B = 33 mT, 29Si with A_zz = 12.5 MHz):
  - storage with the electron in m_s = -1 (as in the PRL) or m_s = 0;
  - T1 = 146-188 us (Nat. Commun. 2024 single centres);
  - unknown double-quantum ratio r = gamma / Omega in {0, 1, 2};
  - compared with the measured stored-entanglement lifetime of 244 +- 17 us (PRL 2026).
- **C. NV-13C** (S = 1, D = 2.87 GHz, B = 0.05 T, T1 = 6 ms at 300 K, r = 2):
  - coupling A_zz from 20 kHz to 2 MHz;
  - passive storage in m_s = 0;
  - plus the fast-dynamics regime (illumination-driven, as in Maurer 2012), modelled as a
    short effective electron T1.

Output: docs/phase2/data/audit_memory.json.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.phase2.en_memory import ENSystem, Storage, one_over_e, storage_curve

OUT = Path("docs/phase2/data")
TIMES = np.logspace(-9, 1, 241)
# quasi-static Gaussian detuning quadrature: 41 points (7 points missed the first decay
# when the phase spread is large: 0.12 s instead of 2.2 ms at 1 GHz / 12.6 kHz)
GH = np.polynomial.hermite_e.hermegauss(41)


def t2n(sy: ENSystem, st: Storage, t1: float, g2_ratio: float = 0.0) -> dict[str, Any]:
    c = storage_curve(sy, st, t1, TIMES, g2_ratio)
    out = {"T2n_s": one_over_e(TIMES, c["coherence"]), "exit_time_s": 1 / c["exit_rate"]}
    if "herald_probability" in c:
        out["herald"] = c["herald_probability"]
        out["conditional"] = c["conditional_coherence"]
    out["coherence"] = c["coherence"]
    return out


def driven_t2n(sy: ENSystem, omega: float, t1: float, sigma_hz: float, pair: tuple[float, float]
               ) -> float:
    """Driven protocol, averaged over a quasi-static Gaussian detuning of rms sigma."""
    from scipy.linalg import expm

    from alphaqchip.phase2.en_memory import (
        _initial_state,
        _nuclear_reduced,
        g1_for_t1,
        hamiltonian_rot,
        jump_operators,
        liouvillian,
        unvec,
        vec,
    )

    st = Storage(m_s=0.5, pair=pair, protocol="driven", omega_hz=omega)
    g1 = g1_for_t1(sy.s, t1, 0.0)
    ls = jump_operators(sy, g1)
    rho0 = _initial_state(sy, st)
    de, dn = sy.dims
    ia, ib = (round(sy.i - m) for m in pair)
    xs, ws = GH
    ws = ws / ws.sum()
    acc = np.zeros(len(TIMES), dtype=complex)
    for x, w in zip(xs, ws, strict=True):
        h = hamiltonian_rot(sy, omega, detuning_hz=sigma_hz * x)
        lv = liouvillian(h, ls)
        for k, t in enumerate(TIMES):
            r = unvec(expm(lv * t) @ vec(rho0), de * dn)
            acc[k] += w * _nuclear_reduced(r, sy)[ia, ib]
    return one_over_e(TIMES, list(2 * np.abs(acc)))


def case_nc60() -> dict[str, Any]:
    n15 = ENSystem(s=1.5, i=0.5, d_hz=17.17e6, a_par_hz=-22.25e6, a_perp_hz=-22.25e6,
                   gamma_n_hz_t=-4.316e6, b0_t=0.34)
    n14 = ENSystem(s=1.5, i=1.0, d_hz=17.17e6, a_par_hz=15.86e6, a_perp_hz=15.86e6,
                   gamma_n_hz_t=3.077e6, b0_t=0.34)
    res: dict[str, Any] = {}
    for label, t1, sigma in (("295 K", 174e-6, 124e3), ("5 K", 0.34, 12.6e3)):
        rows = []
        isotopes = (("15N", n15, [(0.5, -0.5)]), ("14N", n14, [(1.0, 0.0), (1.0, -1.0)]))
        for iso, sy, pairs in isotopes:
            for pair in pairs:
                for g2r in (0.0, 0.5):
                    for ms in (0.5, 1.5):
                        for prot in ("passive", "echo"):
                            r = t2n(sy, Storage(m_s=ms, pair=pair, protocol=prot), t1, g2r)
                            row = {"isotope": iso, "pair": pair, "g2_over_g1": g2r, "m_s": ms,
                                   "protocol": prot, "T2n_s": r["T2n_s"],
                                   "exit_time_s": r["exit_time_s"],
                                   "T2n_over_T1": r["T2n_s"] / t1}
                            if prot == "passive":
                                # heralding: erasure probability and conditional coherence at
                                # the PR #13 readout windows
                                for tw in (206e-6, 1.1e-3, 2.2e-3):
                                    k = int(np.argmin(np.abs(TIMES - tw)))
                                    row[f"at_{tw * 1e6:.0f}us"] = {
                                        "coherence": r["coherence"][k],
                                        "herald": r["herald"][k],
                                        "conditional_coherence": r["conditional"][k]}
                            rows.append(row)
                for omega in (30e6, 100e6, 300e6, 1000e6):
                    for sig in (0.0, sigma):
                        rows.append({"isotope": iso, "pair": pair, "protocol": "driven",
                                     "omega_MHz": omega / 1e6, "detuning_rms_kHz": sig / 1e3,
                                     "T2n_s": driven_t2n(sy, omega, t1, sig, pair),
                                     "T1_s": t1})
        res[label] = {"T1_s": t1, "rows": rows}
    return res


def case_pl6() -> dict[str, Any]:
    rows = []
    for a_perp in (0.0, 1.0e6):
        sy = ENSystem(s=1.0, i=0.5, d_hz=1351e6, a_par_hz=12.5e6, a_perp_hz=a_perp,
                      gamma_n_hz_t=-8.465e6, b0_t=0.033)
        for t1 in (146e-6, 188e-6):
            for r_ratio in (0.0, 1.0, 2.0):
                for ms in (-1.0, 0.0):
                    r = t2n(sy, Storage(m_s=ms, pair=(0.5, -0.5)), t1, r_ratio / 2)
                    rows.append({"a_perp_MHz": a_perp / 1e6, "T1_s": t1, "r_gamma_over_omega":
                                 r_ratio, "m_s": ms, "T2n_s": r["T2n_s"],
                                 "exit_time_s": r["exit_time_s"]})
    return {"measured_storage_lifetime_s": [244e-6, 17e-6],
            "source": "Ren et al., arXiv:2609.13744 / PRL 137, 100803 (2026); T1 from Hu et al., "
                      "Nat. Commun. 15, 10256 (2024), other centres",
            "rows": rows}


def case_nv() -> dict[str, Any]:
    rows = []
    for a in (20e3, 200e3, 2e6):
        sy = ENSystem(s=1.0, i=0.5, d_hz=2.87e9, a_par_hz=a, a_perp_hz=0.0,
                      gamma_n_hz_t=10.705e6, b0_t=0.05)
        for t1_eff, label in ((6e-3, "dark, T1 = 6 ms (300 K)"), (1e-6, "fast dynamics 1 us"),
                              (1e-8, "fast dynamics 10 ns")):
            r = t2n(sy, Storage(m_s=0.0, pair=(0.5, -0.5)), t1_eff, 1.0)
            rows.append({"A_zz_kHz": a / 1e3, "regime": label, "T1_eff_s": t1_eff,
                         "T2n_s": r["T2n_s"], "exit_time_s": r["exit_time_s"]})
    return {"rows": rows, "note": "r = gamma/Omega = 2 (Cambria 2023); the fast-dynamics rows "
            "model the motional-narrowing regime of an illuminated NV (Maurer 2012 measured > 1 s "
            "with RF decoupling of the 13C bath; the bath is not modelled here)"}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out = {"nc60": case_nc60(), "pl6": case_pl6(), "nv": case_nv(),
           "times_grid": {"start_s": float(TIMES[0]), "stop_s": float(TIMES[-1]),
                          "points": len(TIMES), "spacing": "log"},
           "quadrature": "41-point Gauss-Hermite over a quasi-static Gaussian detuning"}
    out["runtime_s"] = time.time() - t0

    def strip(o: Any) -> Any:
        """Drop the full time traces (lists), keep the scalar summaries."""
        if isinstance(o, dict):
            return {k: strip(v) for k, v in o.items()
                    if not (k in ("coherence", "herald", "conditional") and isinstance(v, list))}
        if isinstance(o, list):
            return [strip(v) for v in o]
        if isinstance(o, float) and math.isinf(o):
            return "inf"
        return o

    (OUT / "audit_memory.json").write_text(json.dumps(strip(out), indent=1))
    print(json.dumps(strip(out)["pl6"], indent=1)[:2500])


if __name__ == "__main__":
    main()
