"""Architecture program, Phase 4: Stage-2 (high-fidelity) simulations of the Stage-1 survivors
(islands of S = 3/2 molecules at <= 10 K, data stored in the molecular nitrogen during NV
readout), and the optimal-control and controllability checks of the 2D-addressing problem.

**Sections:**
1. Spectral crowding: central-line gaps vs orientation for 14N, 15N and mixed isotopes.
2. Two-molecule CZ: exact 16-level simulation vs spacing and class offset, with quasi-static
   bath noise per species. Each bath's rms b is fitted as an OU process to the species' Hahn and
   CPMG-16 T2 (alphaqchip.arch.noise.fit_ou); its correlation time is microseconds or longer,
   so it is static over a gate.
3. Electron-nitrogen swap: ENDOR enhancement, duration and error vs static and RF fields.
4. Storage back-action of NV readout on the stored nitrogen.
5. NV-mapped readout: majority voting vs shallow-NV coherence.
6. Optimal control: Lie-algebra dimension and GRAPE CZ in three-spin clusters under one global
   field, for symmetric (two spins in one class) and fully distinct classes.

Output: docs/arch_program/data/stage2.json and stage2.md.

    PYTHONPATH=src python scripts/arch_stage2.py
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

from alphaqchip.arch import grape as gr
from alphaqchip.arch import highfid as hf
from alphaqchip.arch.designs import majority_error
from alphaqchip.arch.noise import fit_ou

OUT = Path("docs/arch_program/data")
J0 = 52.04e6

CLASS_OFFSETS = {"mixed isotopes (14N m_I=0 + 15N)": 11.12e6, "14N m_I 0/+1": 15.86e6,
                 "15N +-1/2": 22.25e6, "gradient 30 MHz": 30e6}
#: species baths at the island operating points (Hahn, CPMG-16), us
BATHS = {
    "C9H8O measured, 295 K": (7.63, 38.2 * (16 / 12.0) ** 0.62),
    "deuterated (CCE 2H), 5 K": (217.3, 2095.0),
    "deuterated + purified (2H only)": (219.0, 2141.0),
}


def spectral(out: dict[str, Any]) -> None:
    res: dict[str, Any] = {}
    for th in range(0, 91, 5):
        dp = hf.d_prime(float(th))
        row: dict[str, Any] = {"Dprime_MHz": dp / 1e6}
        for iso in ("14N", "15N"):
            row[iso] = hf.selective_gaps(iso, dp)
        lines = ([ln for ln in hf.line_spectrum("14N", dp) if ln["m_I"] == 0.0]
                 + hf.line_spectrum("15N", dp))
        gaps = []
        for c in lines:
            if c["kind"] == "central":
                gaps.append(min(abs(o["f_hz"] - c["f_hz"]) for o in lines if o is not c) / 1e6)
        row["mixed_min_gap_MHz"] = min(gaps)
        res[str(th)] = row
    out["spectral"] = res


def bath_sigma() -> dict[str, dict[str, float]]:
    out = {}
    for name, (hahn, cpmg16) in BATHS.items():
        e = math.log(cpmg16 / hahn) / math.log(16.0)
        fit = fit_ou(hahn * 1e-6, e)
        out[name] = {"hahn_us": hahn, "cpmg16_us": cpmg16, "exponent": e,
                     "b_rms_kHz": fit.b / (2 * math.pi) / 1e3, "tau_c_us": fit.tau_c * 1e6,
                     "fit_residual": fit.residual}
    return out


def cz(out: dict[str, Any], baths: dict[str, dict[str, float]]) -> None:
    res = []
    for r in (3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0):
        j = J0 / r**3  # field normal to the island plane
        for src, dl in CLASS_OFFSETS.items():
            g = hf.cz_gate(j, dl, mode="free")
            g.update({"r_nm": r, "classes": src})
            res.append(g)
    out["cz_noise_free"] = res
    # with bath noise (quasi-static), at the class source the islands use
    noisy = []
    for r in (4.0, 5.0, 6.0):
        j = J0 / r**3
        for bname, bp in baths.items():
            sig = bp["b_rms_kHz"] * 1e3
            g = hf.cz_gate(j, CLASS_OFFSETS["mixed isotopes (14N m_I=0 + 15N)"], mode="free",
                           sigma_hz=sig, shots=200, seed=7)
            g.update({"r_nm": r, "bath": bname, "tau_c_us": bp["tau_c_us"]})
            noisy.append(g)
    out["cz_with_bath"] = noisy
    # echo for comparison (pulses at the class-limited Rabi)
    out["cz_echo_comparison"] = [
        {**hf.cz_gate(J0 / 5.0**3, 11.12e6, rabi_hz=1.11e6, mode="echo"), "r_nm": 5.0},
        {**hf.cz_gate(J0 / 5.0**3, 30e6, rabi_hz=3.0e6, mode="echo"), "r_nm": 5.0},
    ]


def swap(out: dict[str, Any]) -> None:
    res = []
    for b0 in (0.05, 0.15, 0.34, 1.2):
        nr_up = hf.nuclear_rabi("14N", b0, 0.5)
        nr_dn = hf.nuclear_rabi("14N", b0, -0.5)
        for b1 in (1e-3, 2e-3, 6e-3, 17e-3):
            for label, t2 in (("5 K deuterated", 2.095e-3), ("77 K deuterated", 0.662e-3),
                              ("300 K deuterated+purified", 0.335e-3)):
                sb = hf.swap_budget("14N", b0, b1, t2)
                res.append({"B0_T": b0, "B1_mT": b1 * 1e3, "T2_dd": label, **sb,
                            "enh_ms+": nr_up["enhancement"], "enh_ms-": nr_dn["enhancement"],
                            "f_nuc_MHz": nr_up["f_MHz"]})
    out["swap"] = res


def backaction(out: dict[str, Any]) -> None:
    out["storage_backaction"] = [hf.storage_shift("14N", 0.15, j) for j in
                                 (0.5e6, 1e6, 3e6, 6.5e6, 10e6)]


def readout(out: dict[str, Any]) -> None:

    res = []
    for depth in (2.0, 3.0, 5.0):
        j = J0 * 2 / depth**3
        t_map = 1 / (2 * j)
        for nv_t2 in (2.5e-6, 20e-6, 100e-6):
            p_shot = 1 - (1 - 0.068) * (1 - t_map / nv_t2)
            m = 1
            while majority_error(p_shot, m) > 0.005 and m < 61:
                m += 2
            res.append({"depth_nm": depth, "J_MHz": j / 1e6, "nv_T2_us": nv_t2 * 1e6,
                        "p_shot": p_shot, "shots": m, "eps": majority_error(p_shot, m),
                        "t_read_us": m * (40e-6 + t_map + 1e-6) * 1e6})
    out["nv_mapped_readout"] = res


def control(out: dict[str, Any]) -> None:
    """Three spin-1/2 qubits in a line (couplings 1 and 1 MHz, end-to-end 1/8 MHz), global x/y
    control. Symmetric: the two end spins share a class. Distinct: three classes."""
    res: dict[str, Any] = {}
    cpl = {(0, 1): 1e6, (1, 2): 1e6, (0, 2): 0.125e6}
    clusters = {"symmetric (ends share a class)": gr.Cluster((0.0, 20e6, 0.0), cpl),
                "distinct classes": gr.Cluster((0.0, 20e6, 45e6), cpl)}
    for name, cl in clusters.items():
        dim = gr.lie_dimension(cl)
        t0 = time.time()
        g = gr.grape(cl, gr.cz(3, 0, 1), total_time=1.2e-6, slices=60, omega_max_hz=10e6,
                     iters=300, seed=1, restarts=3)
        res[name] = {"lie_dimension": dim, "su_dimension": 63, "grape_cz01_infidelity":
                     g["infidelity"], "T_us": 1.2, "slices": 60, "omega_max_MHz": 10,
                     "walltime_s": time.time() - t0}
    res["gradient_check_rel_error"] = gr.gradient_check(
        clusters["distinct classes"], gr.cz(3, 0, 1), 0.5e-6, 10, 10e6)
    out["optimal_control"] = res


def write_md(out: dict[str, Any]) -> None:
    lines = ["# Stage-2 simulations (islands at <= 10 K)", "",
             "Generated by `scripts/arch_stage2.py`; data in `stage2.json`.", "",
             "## 1. Spectral crowding (aligned, theta = 0)", ""]
    sp0 = out["spectral"]["0"]
    lines += [f"- D' = {sp0['Dprime_MHz']:.2f} MHz",
              "- 14N: " + ", ".join(f"m_I {g['m_I']:+.0f}: gap {g['gap_MHz']:.2f} MHz "
                                    f"(Rabi <= {g['rabi_max_MHz']:.2f} MHz)" for g in sp0["14N"]),
              "- 15N: " + ", ".join(f"m_I {g['m_I']:+.1f}: gap {g['gap_MHz']:.2f} MHz"
                                    for g in sp0["15N"]),
              f"- mixed (14N m_I = 0 + 15N): min gap {sp0['mixed_min_gap_MHz']:.2f} MHz", "",
              "## 2. Two-molecule CZ (field normal to the island plane)", "",
              "| r (nm) | classes | J (MHz) | duration (ns) | infidelity | leakage |",
              "|---|---|---|---|---|---|"]
    for g in out["cz_noise_free"]:
        lines.append(f"| {g['r_nm']} | {g['classes']} | {g['J_MHz']:.3f} | "
                     f"{g['duration_ns']:.0f} | {g['infidelity']:.2e} | {g['leakage']:.2e} |")
    lines += ["", "With quasi-static bath noise (mixed-isotope classes, 200 shots):", "",
              "| r (nm) | bath | infidelity | std |", "|---|---|---|---|"]
    for g in out["cz_with_bath"]:
        lines.append(f"| {g['r_nm']} | {g['bath']} | {g['infidelity']:.2e} | "
                     f"{g['infidelity_std']:.1e} |")
    lines += ["", "Baths (OU fits):", ""]
    for n, b in out["baths"].items():
        lines.append(f"- {n}: b = {b['b_rms_kHz']:.3g} kHz rms, tau_c = {b['tau_c_us']:.3g} us")
    lines += ["", "Echo CZ for comparison (5 nm): " + "; ".join(
        f"Rabi {g['rabi_MHz']:.2f} MHz: {g['infidelity']:.2e}" for g in out["cz_echo_comparison"]),
        "", "## 3. Electron-nitrogen swap (14N)", "",
        "| B0 (T) | B1 (mT) | enhancement | RF pi (us) | swap (us) | T2_dd | error |",
        "|---|---|---|---|---|---|---|"]
    for s in out["swap"]:
        lines.append(f"| {s['B0_T']} | {s['B1_mT']:.0f} | {s['enhancement']:.1f} | "
                     f"{s['t_rf_pi_us']:.3g} | {s['t_swap_us']:.3g} | {s['T2_dd']} | "
                     f"{s['eps_decoherence']:.2e} |")
    lines += ["", "## 4. Storage back-action (NV flip, 8.1 us dwell)", ""]
    for b in out["storage_backaction"]:
        lines.append(f"- J = {b['J_MHz']:.1f} MHz: shift {b['shift_Hz']:.3g} Hz, phase per "
                     f"dwell {b['phase_per_dwell_rad']:.2e} rad")
    lines += ["", "## 5. NV-mapped readout (resonant, majority vote to 0.5 %)", "",
              "| NV depth (nm) | NV T2 (us) | p per shot | shots | time (us) |",
              "|---|---|---|---|---|"]
    for r in out["nv_mapped_readout"]:
        lines.append(f"| {r['depth_nm']} | {r['nv_T2_us']:.3g} | {r['p_shot']:.3f} | "
                     f"{r['shots']} | {r['t_read_us']:.0f} |")
    oc = out["optimal_control"]
    lines += ["", "## 6. Optimal control and controllability (3 spins, global field)", ""]
    for n in ("symmetric (ends share a class)", "distinct classes"):
        lines.append(f"- {n}: Lie dimension {oc[n]['lie_dimension']} of 63; GRAPE CZ(0,1) "
                     f"infidelity {oc[n]['grape_cz01_infidelity']:.2e}")
    lines.append(f"- GRAPE gradient check: relative error {oc['gradient_check_rel_error']:.1e}")
    (OUT / "stage2.md").write_text("\n".join(lines) + "\n")


def main() -> None:
    out: dict[str, Any] = {}
    t0 = time.time()
    spectral(out)
    out["baths"] = bath_sigma()
    cz(out, out["baths"])
    swap(out)
    backaction(out)
    readout(out)
    control(out)
    out["walltime_s"] = time.time() - t0
    (OUT / "stage2.json").write_text(json.dumps(out, indent=1, default=float))
    write_md(out)
    print((OUT / "stage2.md").read_text())


if __name__ == "__main__":
    main()
