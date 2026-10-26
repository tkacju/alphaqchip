#!/usr/bin/env python
"""Room-temperature ququart study, loops 6-7: routes B and C, mechanism benchmarks, clock
transitions, and a fair comparison of encodings.

    PYTHONPATH=src python scripts/rtq_routes_compare.py

1. Route B (fullerene + chromophore). The chromophore's photoexcited triplet acts as the
   pumping ancilla:
   - its "reset" is the excited-state cycle (re-excitation after the triplet has decayed);
   - its polarisation is the ISC sublevel ratio.
   Same population model as route A, with tau_T in place of the NV reset. Illustrative
   chromophore values are labelled [I].
2. Route C (photoexcited radical-chromophore quartet), with literature numbers:
   - the computational window per excitation and the gates per window;
   - the best |Phi4> fidelity any unitary can reach from the ISC-polarised quartet (largest
     eigenvalue squared).
3. Clock transitions of the 12-level spectrum (0.2-60 mT, three orientations).
4. Fair comparison:
   - native ququart vs a qubit encoded in the same molecule vs two physical qubits (two
     molecules) vs alternative quartets;
   - matched initialisation, control, readout and noise (numbers from loops 1-5).

Output: results/rt_ququart/routes_compare.json
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys import ququart_nv as nv

OUT = Path("results/rt_ququart")


def route_b() -> dict[str, Any]:
    """Population pumping by a photoexcited chromophore triplet (ancilla) at a dipolar distance
    of 1.5 nm (covalent dyad, [I]); exchange is fast (g ~ 10 MHz), so the cycle time is set
    by the triplet lifetime tau_T (the ancilla must return to its diamagnetic ground state
    before it can be excited again)."""
    rows = []
    g = {3: 10e6, 2: 11.5e6, 1: 10e6}  # [I] ~ (3/4) J(1.5 nm) sqrt2 {sqrt3, 2, sqrt3}
    for p_eff in (0.6, 0.76, 0.9):  # [I] fraction of triplets in the pumping sublevel
        for tau_t in (0.1e-6, 1e-6, 10e-6, 46e-6, 200e-6):
            spec = nv.PumpSpec(p0=p_eff, t_reset_s=tau_t, t2star_f_s=2e-6,
                               t2star_a_s=0.1e-6, t2_a_s=1.2e-6)
            r = nv.pump(spec, g, rounds=400)
            rows.append({"ancilla_polarisation": p_eff, "tau_T_us": tau_t * 1e6,
                         "P0": r["P0_steady"], "t90_us": r["t_90pc_us"]})
    return {"rows": rows,
            "hamiltonian_perturbation": {
                "triplet_dipolar_shift_MHz_at_1.5nm": nv.dipolar_j_hz(1.5, 2.0, 2.0) / 1e6,
                "phase_kick_per_excitation_rad": 2 * math.pi * nv.dipolar_j_hz(1.5, 2.0, 2.0)
                * 1e-6,
                "verdict": "while the triplet exists the N spin lines shift by ~15 MHz x m_T; "
                           "an excitation during computation randomises every coherence (phase "
                           "kick >> 2 pi for any microsecond-scale lifetime); excitation is "
                           "compatible with initialisation only, never with storage"},
            "paramagnetic_ground_state": "a Cu(II) porphyrin partner suppressed the N@C60 "
                                         "ESR signal through a 27.0 MHz dipolar coupling; "
                                         "demetalation recovered 82 % (Liu et al., JACS "
                                         "2012): the chromophore ground state must be "
                                         "diamagnetic",
            "labels": "[I] illustrative chromophore parameters; matching fields not designed"}


def route_c() -> dict[str, Any]:
    """Photoexcited quartets: window, gates per window, mixed initial state."""
    systems = {
        "TTM-1Cz-An quartet (Gorgon 2023)": {
            "window_us": 0.434, "window_basis": "dominant delayed-emission lifetime 434 ns "
            "(295 K, toluene); echoes detectable to 10 us at 295 K in PMMA (detectability, "
            "not a coherence time); T_m 1.5 us at 80 K", "yield": 0.73,
            "populations": [0.1, 0.4, 0.4, 0.1],
            "pop_basis": "[I] prompt majority in m_s = +-1/2 (measured qualitatively); "
                         "split illustrative"},
        "VO-FP trip-quartet (Privitera 2025)": {
            "window_us": 46.3, "window_basis": "FP triplet decay 46.3 us at room temperature "
            "(toluene); polarisation emissive at 0.5 us, absorptive within ~1 us (spin-lattice "
            "relaxation); no coherent control reported at room temperature", "yield": None,
            "populations": [0.3, 0.2, 0.2, 0.3],
            "pop_basis": "[I] non-Boltzmann but weak; fitted parameters a, r ~ 0.1"},
    }
    out = {}
    for name, s in systems.items():
        p = np.array(s["populations"])
        lam = float(p.max())
        out[name] = {**s, "max_Phi4_fidelity_any_unitary": lam**2,
                     "entanglement_witness_reachable": lam**2 > 0.25,
                     "gates_per_window_at_50ns": s["window_us"] / 0.05}
    out["SiC V_Si ensemble (Soltamov 2019)"] = {
        "temperature": "room temperature", "initialisation": "optical pumping into m_S = "
        "+-1/2 (a Kramers pair, not one level)", "T2star_ns": [168, 357],
        "rabi_pi_us": 1.2, "readout": "ODMR (Delta PL/PL), ensemble",
        "max_Phi4_fidelity_any_unitary": 0.5**2,
        "note": "S = 3/2 benchmark: optical interface demonstrated; one-level initialisation "
                "and four-outcome readout not demonstrated"}
    return out


def clock() -> dict[str, Any]:
    out = {}
    for th in (0.0, 20.0, 90.0):
        cts = [c for c in q.clock_transitions(math.radians(th), b_max=60e-3, step=0.02e-3)
               if c["f_MHz"] > 1.0]
        for c in cts:
            c["levels"] = list(c["levels"])
        best = sorted(cts, key=lambda c: abs(c["df_dD"]) + abs(c["df_dE"]))[:5]
        out[f"theta_{th:.0f}"] = {"count": len(cts),
                                  "B_max_mT": max(c["B_mT"] for c in cts),
                                  "median_abs_curvature_MHz_per_mT2": float(np.median(
                                      [abs(c["curvature_MHz_per_mT2"]) for c in cts])),
                                  "median_abs_df_dD": float(np.median(
                                      [abs(c["df_dD"]) for c in cts])),
                                  "least_zfs_sensitive": best, "all": cts}
    return out


def fair(spin: dict[str, Any], route_a: dict[str, Any], pair: dict[str, Any]
         ) -> list[dict[str, Any]]:
    """Matched resources: the same molecule, NV pumping (p0 = 0.85), readout chain, noise."""
    p0 = route_a["pumping"]["sensitivity"][0]["P0"]
    lit = route_a["readout"]["literature components"]
    tgt = route_a["readout"]["target"]
    best = spin["best_orientation"]
    l14, l15 = best["14N"]["max_pi_us"], best["15N"]["max_pi_us"]
    t2 = q.T2_HAHN_RT * 1e6
    # one-bit readout = round 1 only (parity bit), same component errors
    one_bit = {}
    for name, spec in (("lit", nv.ReadoutSpec()), ("tgt", nv.ReadoutSpec(
            j_zz_hz=1.0e6, nv_prep_error=0.02, t2_nv_s=100e-6, inversion_error=0.005,
            write_s=5e-6, write_error=0.005, nuclear_readout_fidelity=0.99, t1_s=273e-6))):
        e = nv.memory_bit_error(spec, 1 / (2 * spec.j_zz_hz))
        r = 1 - spec.nuclear_readout_fidelity
        one_bit[name] = (1 - e) * (1 - r) + e * r
    cz = next(r for r in pair["cz_scan"] if r["config"] == "14N m_I +1 / -1"
              and r["r_nm"] == 5.0)
    rows = [
        {"encoding": "native ququart (one 14N@C60-C9H8O, one m_I manifold)", "levels": 4,
         "qubit_equivalent": 2, "pumping_steps": 3, "P_init": p0,
         "readout_rounds": 2, "assignment_fidelity_lit_target": [lit["assignment_fidelity"],
                                                                 tgt["assignment_fidelity"]],
         "arbitrary_gate_in_register_us": 4 * l14,
         "gate_over_T2": 4 * l14 / t2, "max_coherence_order": 3,
         "shortest_coherence_us": q.T2_TQ_RT * 1e6,
         "note": "a 'two-qubit' gate between the embedded qubits is one level permutation; "
                 "no gate to a third qubit without an intermolecular coupling"},
        {"encoding": "qubit in the same molecule {-3/2, -1/2} (two levels idle)", "levels": 2,
         "qubit_equivalent": 1, "pumping_steps": 3, "P_init": p0, "readout_rounds": 1,
         "assignment_fidelity_lit_target": [one_bit["lit"], one_bit["tgt"]],
         "arbitrary_gate_in_register_us": l14, "gate_over_T2": l14 / t2,
         "max_coherence_order": 1, "shortest_coherence_us": t2,
         "note": "same pumping cost; leakage to +1/2, +3/2 must be monitored"},
        {"encoding": "two physical qubits (two molecules, m_I +1 / -1, 5 nm)", "levels": "2x2",
         "qubit_equivalent": 2, "pumping_steps": "3 per molecule", "P_init": p0**2,
         "readout_rounds": "1 per molecule (needs an NV per molecule or shared NV readout)",
         "assignment_fidelity_lit_target": [one_bit["lit"] ** 2, one_bit["tgt"] ** 2],
         "arbitrary_gate_in_register_us": 3 * cz["t_gate_ns"] / 1e3 + 4 * l14,
         "gate_over_T2": (3 * cz["t_gate_ns"] / 1e3 + 4 * l14) / t2,
         "max_coherence_order": 1, "shortest_coherence_us": t2,
         "note": f"CZ by free evolution: {cz['t_gate_ns']:.0f} ns, Ising-model error "
                 f"{cz['cz_error']:.1e}"},
        {"encoding": "native ququart, 15N-labelled derivative (not synthesised)", "levels": 4,
         "qubit_equivalent": 2, "pumping_steps": 3, "P_init": p0, "readout_rounds": 2,
         "assignment_fidelity_lit_target": [lit["assignment_fidelity"],
                                            tgt["assignment_fidelity"]],
         "arbitrary_gate_in_register_us": 4 * l15, "gate_over_T2": 4 * l15 / t2,
         "max_coherence_order": 3, "shortest_coherence_us": q.T2_TQ_RT * 1e6,
         "note": "two nuclear manifolds; 12 MHz minimum line separation"},
    ]
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    spin = json.loads((OUT / "spin_model.json").read_text())
    route_a = json.loads((OUT / "route_a.json").read_text())
    pair = json.loads((OUT / "pair.json").read_text())
    res = {"route_b": route_b(), "route_c": route_c(), "clock_transitions": clock(),
           "fair_comparison": fair(spin, route_a, pair)}
    (OUT / "routes_compare.json").write_text(json.dumps(res, indent=1, default=float))
    for r in res["route_b"]["rows"]:
        print(r)
    for k, v in res["route_c"].items():
        print(k, {kk: vv for kk, vv in v.items() if kk in ("window_us",
              "max_Phi4_fidelity_any_unitary", "gates_per_window_at_50ns")})
    for k, v in res["clock_transitions"].items():
        print(k, {kk: vv for kk, vv in v.items() if kk not in ("all", "least_zfs_sensitive")})
    for r in res["fair_comparison"]:
        print(r)


if __name__ == "__main__":
    main()
