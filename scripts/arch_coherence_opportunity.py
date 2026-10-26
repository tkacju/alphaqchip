"""Architecture program: the coherence opportunity of N@C60-C9H8O. Mechanisms behind the 7.63 us
Hahn and the CPMG gain to 38.2 us, and what each lever would give.

**Sections:**
1. **Electron-bath consistency.** The paramagnetic concentration that would produce the fitted
   fast bath, through the dipolar half-width 1/T_ID = K n with K = pi mu0 g^2 muB^2 / (9 sqrt3
   hbar) = 8.26e-13 cm^3/s (g = 2). Compared with the N@C60 concentration of the sample
   (7e-3 %).
2. **Mechanism table.** The share of the Hahn and CPMG-16 decay rates for each mechanism, from
   docs/arch_program/data/coherence.json (CCE, coherence-order analysis, OU fit), each with
   its decisive test.
3. **Clock transitions.** Clock points vs orientation (alphaqchip.arch.clock). Each one gets
   the magnetic-noise suppression for the fitted bath and its residual hyperfine and ZFS
   sensitivities.
4. **Lever predictions.** Deuteration, purification, and both, at 295, 250, 77 and 5 K
   (alphaqchip.arch.designs species), with the CCE structure range.
5. **Dense decoupling.** T2 vs the number of CPMG pulses under the fitted OU bath, capped at
   2 T1. This is an extrapolation beyond the measured pulse numbers.

Output: docs/arch_program/data/coherence_opportunity.json and coherence_opportunity.md.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from alphaqchip.arch import clock
from alphaqchip.arch.designs import species_at
from alphaqchip.arch.noise import ou_t2

OUT = Path("docs/arch_program/data")
K_ID = 8.26e-13  # cm^3/s (rad/s per cm^-3)
A_LATTICE = 15.1e-8  # cm (model fcc solid)
N_MOL = 4 / A_LATTICE**3  # molecules per cm^3
J0 = 52.04e6  # Hz nm^3
GAMMA_E = 28.025e9  # Hz/T


def electron_bath(coh: dict[str, Any]) -> dict[str, Any]:
    b_fit = coh["ou_fit"]["b_rms_kHz"] * 1e3
    rows = []
    for b in (b_fit, 124e3):
        n = 2 * math.pi * b / K_ID
        spacing_nm = (1.0 / n) ** (1 / 3) * 1e7
        j = J0 / spacing_nm**3
        rows.append({"b_rms_kHz": b / 1e3, "n_cm3": n, "fraction_of_molecules": n / N_MOL,
                     "mean_spacing_nm": spacing_nm, "typical_coupling_kHz": j / 1e3,
                     "flip_flop_time_us": 1e6 / (2 * math.pi * j)})
    n_n = 7e-5 * N_MOL
    return {"K_ID_cm3_per_s": K_ID, "molecules_per_cm3": N_MOL, "needed": rows,
            "nc60_itself": {"n_cm3": n_n, "half_width_kHz": K_ID * n_n / (2 * math.pi) / 1e3},
            "fitted_tau_c_us": coh["ou_fit"]["tau_c_us"],
            "reading": "an electron bath of 0.6-1e18 cm^-3 (about 0.05-0.08 % of molecules) "
                       "reproduces both the fitted rms and its correlation time; N@C60 itself "
                       "(7e-3 %) gives about 11 kHz. Paramagnetic implantation byproducts at "
                       "about 10x the N@C60 count are the leading hypothesis (testable by EPR "
                       "spin counting and HPLC purification)."}


def mechanisms(coh: dict[str, Any]) -> list[dict[str, Any]]:
    cce = coh["cce"]
    hahn = 7.63
    h_vals = [v["T2_us"] for k, v in cce.items() if k.startswith("1H") and k.endswith("hahn")]
    h_lo, h_hi = min(h_vals), max(h_vals)
    oa = coh["order_analysis"]
    t1 = 174.0
    cpmg16_meas = 7.63 * 16**0.62
    return [
        {"mechanism": "proton (1H) nuclear bath of the addend",
         "evidence": f"CCE on the model solid: Hahn {h_lo:.3g}-{h_hi:.3g} us across lattice "
                     "constant and addend geometry (+-10 %); CPMG-16 163 us",
         "share_hahn": [hahn / h_hi, min(1.0, hahn / h_lo)],
         "share_cpmg16": [cpmg16_meas / 163.0 * 0.8, cpmg16_meas / 163.0 * 1.25],
         "test": "deuterated derivative (Hahn: 2H CCE 219 us bath)",
         "prediction": "deuteration alone: Hahn 7.6 -> 10-13 us at 295 K if the other bath stays"},
        {"mechanism": "fast electron-spin bath (paramagnetic byproducts)",
         "evidence": "OU fit b = 84-124 kHz, tau_c 8-20 us; the proton bath alone decouples far "
                     "faster under CPMG than measured (CCE CPMG-2 51 us vs measured ~12 us)",
         "share_hahn": [max(0.0, 1 - min(1.0, hahn / h_lo)), 1 - hahn / h_hi],
         "share_cpmg16": [0.7, 0.85],
         "test": "EPR spin counting of all g ~ 2 species; HPLC purification; concentration "
                 "series (T2 ~ 1/n_e)",
         "prediction": "purified: Hahn -> 12-25 us (proton limited); CPMG-16 -> 100-160 us"},
        {"mechanism": "ZFS (S_z^2) modulation by lattice motion",
         "evidence": f"coherence-order analysis: S_z-linear exponent p = {oa['p_Sz_linear']:.2f};"
                     f" S_z^2 at most {oa['share_of_dq_decay_Sz2_upper95'] * 100:.0f} % of the "
                     "double-quantum decay (95 %)",
         "share_hahn": [0.0, 0.0], "share_cpmg16": [0.0, 0.0],
         "test": "central vs double-quantum T2 vs temperature",
         "prediction": "minor for the central transition (Delta m^2 = 0)"},
        {"mechanism": "hyperfine modulation A(t) m_I S_z",
         "evidence": "S_z-linear and indistinguishable from magnetic noise in the order analysis",
         "share_hahn": [0.0, 1.0], "share_cpmg16": [0.0, 1.0],
         "test": "T2 per nitrogen manifold (m_I = 0 vs +-1): hyperfine noise spares m_I = 0",
         "prediction": "if dominant, m_I = 0 lines are much longer-lived (decides clock-point "
                       "value)"},
        {"mechanism": "spin-lattice relaxation (T1 = 174 us)",
         "evidence": "measured; T2 <= 2 T1 = 348 us",
         "share_hahn": [hahn / (2 * t1), hahn / (2 * t1)],
         "share_cpmg16": [cpmg16_meas / (2 * t1), cpmg16_meas / (2 * t1)],
         "test": "inversion recovery vs temperature (measured law T^2.2)",
         "prediction": "a 2-5 % floor at 295 K; 250 K: T1 250 us"},
        {"mechanism": "orientation / host disorder (static)",
         "evidence": "refocused by the Hahn echo; sets T2* and the powder linewidth",
         "share_hahn": [0.0, 0.0], "share_cpmg16": [0.0, 0.0],
         "test": "oriented film (M2)", "prediction": "affects addressing, not T2"},
    ]


def clocks() -> list[dict[str, Any]]:
    out = []
    for th in (0.0, 30.0, 54.7, 90.0):
        for p in clock.scan(th, 0.0, b_max_t=0.03, steps=600):
            curv = p.curvature_MHz_per_mT2 * 1e6 * 1e6  # Hz/T^2
            row = {"theta_deg": th, "field_mT": p.field_mT, "freq_MHz": p.freq_MHz,
                   "curvature_MHz_per_mT2": p.curvature_MHz_per_mT2, "dfdA": p.dfdA,
                   "dfdD": p.dfdD, "drive": p.drive, "levels": list(p.levels)}
            for b in (84e3, 124e3):
                db = b / GAMMA_E
                row[f"residual_Hz_at_b{b / 1e3:.0f}k"] = clock.noise_at_clock(curv, db)
                row[f"suppression_at_b{b / 1e3:.0f}k"] = b / max(
                    clock.noise_at_clock(curv, db), 1e-9)
            out.append(row)
    seen, uniq = set(), []
    for r in out:
        key = (r["theta_deg"], round(r["field_mT"], 3), round(r["freq_MHz"], 3))
        if key not in seen:
            seen.add(key)
            uniq.append(r)
    return uniq


def levers() -> list[dict[str, Any]]:
    out = []
    for t in (295.0, 250.0, 77.0, 5.0):
        for n in ("C9H8O_measured", "C9H8O_T1tracking", "C9H8O_deuterated",
                  "C9H8O_deuterated_purified"):
            sp = species_at(n, t)
            if sp is None:
                continue
            out.append({"T_K": t, "species": n, "T2_hahn_us": sp.t2_hahn * 1e6,
                        "T2_cpmg16_us": sp.t2_dd * 1e6, "T1_us": sp.t1 * 1e6})
    return out


def dense_dd(coh: dict[str, Any]) -> list[dict[str, Any]]:
    b = coh["ou_fit"]["b_rad_s"]
    tau = coh["ou_fit"]["tau_c_us"] * 1e-6
    out = []
    for n in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        t = ou_t2(b, tau, n)
        out.append({"n_pulses": n, "T2_fast_bath_us": t * 1e6,
                    "T2_capped_us": min(t, 348e-6) * 1e6,
                    "measured": n <= 16})
    return out


def main() -> None:
    coh = json.loads((OUT / "coherence.json").read_text())
    out = {"electron_bath": electron_bath(coh), "mechanisms": mechanisms(coh),
           "clock_points": clocks(), "levers": levers(), "dense_dd": dense_dd(coh)}
    (OUT / "coherence_opportunity.json").write_text(json.dumps(out, indent=1, default=float))
    eb = out["electron_bath"]
    lines = ["# Coherence opportunity: mechanisms and levers", "",
             "Generated by `scripts/arch_coherence_opportunity.py`.", "",
             "## 1. Electron-bath consistency", ""]
    for r in eb["needed"]:
        lines.append(f"- b = {r['b_rms_kHz']:.0f} kHz rms needs n = {r['n_cm3']:.2g} cm^-3 "
                     f"({r['fraction_of_molecules'] * 100:.3f} % of molecules); spacing "
                     f"{r['mean_spacing_nm']:.1f} nm, coupling {r['typical_coupling_kHz']:.0f} kHz,"
                     f" flip-flop time {r['flip_flop_time_us']:.1f} us (fitted tau_c "
                     f"{eb['fitted_tau_c_us']:.1f} us)")
    lines += [f"- N@C60 itself (7e-3 %): {eb['nc60_itself']['half_width_kHz']:.0f} kHz",
              f"- Reading: {eb['reading']}", "", "## 2. Mechanisms", "",
              "| mechanism | evidence | share of Hahn rate | share of CPMG-16 rate | test | "
              "prediction |", "|---|---|---|---|---|---|"]
    for m in out["mechanisms"]:
        lines.append(f"| {m['mechanism']} | {m['evidence']} | {m['share_hahn'][0]:.0%}-"
                     f"{m['share_hahn'][1]:.0%} | {m['share_cpmg16'][0]:.0%}-"
                     f"{m['share_cpmg16'][1]:.0%} | {m['test']} | {m['prediction']} |")
    lines += ["", "## 3. Clock transitions (allowed, |drive|^2 >= 0.02)", "",
              "| theta | B (mT) | f (MHz) | f'' (MHz/mT^2) | df/dA | df/dD | magnetic-noise "
              "suppression (b = 84-124 kHz) |", "|---|---|---|---|---|---|---|"]
    for c in out["clock_points"]:
        lines.append(f"| {c['theta_deg']} | {c['field_mT']:.3f} | {c['freq_MHz']:.2f} | "
                     f"{c['curvature_MHz_per_mT2']:.3g} | {c['dfdA']:.2f} | {c['dfdD']:.2f} | "
                     f"{c['suppression_at_b124k']:.3g}-{c['suppression_at_b84k']:.3g}x |")
    lines += ["", "Clock points sit at 0.1-1 mT and 5-60 MHz; they suppress magnetic-bath noise "
              "strongly but keep df/dA ~ 0.2-4 and df/dD ~ 0.1-0.5, so their value depends on "
              "the m_I-resolved T2 test.", "", "## 4. Levers (species models)", "",
              "| T (K) | species | T2 Hahn (us) | T2 CPMG-16 (us) | T1 (us) |",
              "|---|---|---|---|---|"]
    for v in out["levers"]:
        lines.append(f"| {v['T_K']:.0f} | {v['species']} | {v['T2_hahn_us']:.3g} | "
                     f"{v['T2_cpmg16_us']:.3g} | {v['T1_us']:.3g} |")
    lines += ["", "## 5. Dense decoupling (fast bath only; capped at 2 T1 = 348 us at 295 K)", "",
              "| pulses | T2 (us) | capped | measured range |", "|---|---|---|---|"]
    for d in out["dense_dd"]:
        lines.append(f"| {d['n_pulses']} | {d['T2_fast_bath_us']:.3g} | "
                     f"{d['T2_capped_us']:.3g} | {'yes' if d['measured'] else 'extrapolated'} |")
    (OUT / "coherence_opportunity.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
