"""Phase IV, Task 5: independent QEC cross-validation.

**Parts:**
- **A.** The independent Pauli-frame simulator (`alphaqchip.phase4.frames`: own layout,
  schedule, frames and decoder graph) against the Stim pipeline, base island noise without
  leakage, d = 3-9. The d = 3 discrepancy is traced: with the correlated ZZ channel, Stim's
  DEM holds two parallel boundary edges with different observables, and pymatching's merge
  keeps the wrong one. Shown with and without ZZ.
- **B.** Leakage and periodic explicit repair:
  - the Phase III operating point (ideal flags), k = 1;
  - the complete Protocol A design (b), k = 2;
  - frames vs the Stim-based periodic sampler, d = 5, 7, 9.
- **C.** Exact coherent repetition codes, d = 3-9, quasi-static detuning frozen over the
  memory:
  - one coherent window per round;
  - four windows adding coherently within a round;
  - each against the Pauli-twirled models.
- **D.** The NV register: an exact density-matrix round of the phase-flip code on three
  pairs, with the corrected DD-only CNOT and the exact readout channel, at 0.5 T and 1 T,
  site 1478. Logical error per round and per matched elapsed time, memory basis vs
  arbitrary states. The electron T1 floor is added from Task 2.
- **E.** State-dependent readout leakage of a pair (the interference dark state).

Output: docs/phase4/data/independent_qec.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from phase2_candidate_c import Island
from phase4_island_repair import inputs, specs, t_pass

from alphaqchip.arch.qec_sim import surface_memory
from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase4 import coherent_rep as cr
from alphaqchip.phase4 import nv_control as nc
from alphaqchip.phase4 import nv_register as nr
from alphaqchip.phase4.frames import FrameModel, FrameRepair, FrameSim
from alphaqchip.phase4.island_sampler import (
    RepairSchedule,
    RepairSpec,
    ideal_table,
    periodic_memory,
)
from alphaqchip.qec.correlated import per_round
from alphaqchip.qec.dem_matching import matching_from_circuit, matching_from_dem
from alphaqchip.qec.nv_rt_register import baseline_illuminated
from alphaqchip.spin import nv_relaxation

OUT = Path("docs/phase4/data")
SEED = 20261014


def stim_memory(n: Any, d: int, shots: int, seed: int) -> dict[str, Any]:
    circ = surface_memory(d, d, n)
    m = matching_from_circuit(circ)  # ALPHAQCHIP_DECODER=legacy reproduces docs/phase4/data
    det, obs = circ.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    err = int(np.sum(np.any(m.decode_batch(det) != obs, axis=1)))
    return {"errors": err, "shots": shots, "per_round": per_round(err / shots, d)}


def part_a(quick: bool) -> dict[str, Any]:
    n, _ = Island().channels()
    out: dict[str, Any] = {}
    shots = {3: 100_000, 5: 60_000, 7: 30_000, 9: 16_000}
    for label, nn in (("base", n), ("no ZZ", replace(n, p_zz=0.0))):
        rows = {}
        for d in (3, 5, 7, 9):
            s = shots[d] // (4 if quick else 1)
            fr = FrameSim(d, d, FrameModel(nn)).memory(s, seed=SEED + d)
            st = stim_memory(nn, d, s, SEED + 100 + d)
            rows[d] = {"frames": {k: fr[k] for k in ("errors", "shots", "per_round")},
                       "stim": st}
            print("A", label, d, f"frames {fr['per_round']:.3e} stim {st['per_round']:.3e}",
                  flush=True)
        out[label] = rows
    # the d = 3 decoder artefact: the merged D0 boundary edge
    circ = surface_memory(3, 3, n)
    dem = circ.detector_error_model(decompose_errors=True)
    m = matching_from_dem(dem, "legacy")  # the artefact: pymatching's own merge
    d0 = [str(e) for e in dem if e.type == "error"
          and [t.val for t in e.targets_copy() if t.is_relative_detector_id()] == [0]]
    merged = [a for u, v, a in m.edges() if u == 0 and v is None]
    out["d3_artefact"] = {"dem_errors_on_D0_alone": d0,
                          "pymatching_merged_boundary_edge_D0": {
                              k: (sorted(v) if isinstance(v, set) else v)
                              for k, v in merged[0].items()} if merged else None}
    return out


def part_b(quick: bool) -> dict[str, Any]:
    isl = Island()
    n, lk = isl.channels()
    out: dict[str, Any] = {}
    op = json.loads(Path("docs/phase3/data/island_lru.json").read_text())["operating_point"]
    sp = op["spectator_by_r"]["25.0"]
    ind = op["induced_isolated"] + sp["induced"]
    t_layer = 14.64 * (op["t_coherent"] + 5e-6)
    tab3 = ideal_table(op["repair"], ind)
    inp = inputs()
    data, anc = specs(inp, "b", inp["mol_reset_ref_to_flagged"]
                      + 0.0049 * (1 - inp["mol_reset_flagged_to_ref"]))
    tp = t_pass(inp, "A", "b")
    cases = {
        "Phase III operating point, k = 1": (
            1, t_layer, RepairSpec(tab3, depol=op["disturb"], spectator=sp["spectator"]),
            RepairSpec(tab3, depol=op["disturb"], spectator=sp["spectator"])),
        "Protocol A design (b), k = 2": (2, tp, data, anc),
    }
    shots = {5: 40_000, 7: 24_000, 9: 12_000}
    for label, (k, tpass, dspec, aspec) in cases.items():
        rows = {}
        pz = tpass / isl.t2n / 2 + 0.5 * tpass / isl.t_exit_storage
        px = 0.5 * tpass / isl.t_exit_storage
        seep = tpass / isl.t_exit_storage
        fm = FrameModel(n, p_leak_cx=isl.p_leak_cz, p_seep=lk.p_seep, every=k, pz_pass=pz,
                        px_pass=px, seep_pass=seep, burn_rounds=10 * k + 10,
                        data_repair=FrameRepair(dspec.table, dspec.eps_flagged, dspec.eps_other,
                                                dspec.depol + dspec.spectator, dspec.z_extra,
                                                True),
                        anc_repair=FrameRepair(aspec.table, aspec.eps_flagged, aspec.eps_other,
                                               aspec.depol + aspec.spectator, 0.0,
                                               aspec.repaired_random))
        sched = RepairSchedule(every=k, t_pass=tpass, burn_rounds=10 * k + 10, data=dspec,
                               ancilla=aspec)
        for d in (5, 7, 9):
            s = shots[d] // (4 if quick else 1)
            t0 = time.time()
            fr = FrameSim(d, d, fm).memory(s, seed=SEED + 7 * d)
            st = periodic_memory(n, isl.p_leak_cz, lk.p_seep, sched, d, d, s, seed=SEED + 9 * d)
            rows[d] = {"frames": {k_: fr[k_] for k_ in ("errors", "shots", "per_round")},
                       "stim_periodic": {k_: st[k_] for k_ in ("errors", "shots", "per_round")}}
            print("B", label, d, f"frames {fr['per_round']:.3e} stim {st['per_round']:.3e}",
                  f"({time.time() - t0:.0f}s)", flush=True)
        out[label] = rows
    return out


def part_c(quick: bool) -> dict[str, Any]:
    """Coherent vs twirled. The per-window angle is set so that the twirled per-round flip
    probability is p_target; 'four windows' adds four windows coherently within a round."""
    out: dict[str, Any] = {"cases": []}
    shots = {3: 40_000, 5: 40_000, 7: 30_000, 9: 30_000}
    for p_target in (0.03, 0.015):
        for n_win in (1, 4):
            # twirled per-round probability n_win * sin^2(theta_w/2) = p_target
            theta_w = 2 * math.asin(math.sqrt(p_target / n_win))
            # theta_w here is the rms of a Gaussian quasi-static angle: E[sin^2] ~ theta^2/4
            sig_w = 2 * math.sqrt(p_target / n_win)
            for d in (3, 5, 7, 9):
                s = shots[d] // (4 if quick else 1)
                res = {}
                for mode in ("coherent", "pauli_frozen"):
                    res[mode] = cr.run(d, d, n_win * sig_w, 0.005, s, mode, seed=SEED + d)
                # island-style twirl: n_win independent windows -> p = n_win * E[sin^2]
                iid = cr.run(d, d, sig_w * math.sqrt(n_win), 0.005, s, "pauli_iid",
                             seed=SEED + d)
                res["pauli_iid_independent_windows"] = iid
                out["cases"].append({"p_target": p_target, "n_windows": n_win, "d": d,
                                     "theta_window_rms": sig_w, "results": res})
                print("C", p_target, n_win, d, {k: f"{v['per_round']:.2e}" for k, v in
                                                 res.items()}, flush=True)
                _ = theta_w
    return out


def part_d() -> dict[str, Any]:
    tab = lp.site_table(2.5, 0.7)
    orbs = {ob["orbit"]: ob for ob in lp.orbit_summary(tab)}
    gates = {r["orbit"]: r for r in json.loads(
        Path("docs/phase3/data/pair_gates.json").read_text())["rows"]}
    out: dict[str, Any] = {}
    ob = orbs[1478]
    mem = [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]
    for b in ("0.5", "1.0"):
        fld = o.Field(float(b))
        crot = gates[1478]["fields"][b]["crot"]
        gate = nr.dd_only_gate(mem, fld, crot["tau_s"], crot["units"])
        chan = nr.readout_channel(mem, fld)
        coh = nr.one_round(gate, None)
        full = nr.one_round(gate, chan)
        t_round = 4 * gate.duration_s + 2 * 200 * 2.5e-6
        rows = {}
        for tk in (300.0, 200.0, 150.0, 100.0, 77.0):
            t1 = nv_relaxation.t1(tk)
            p_t1 = nc.t1_floor(gate.duration_s, t1)  # per CNOT, electron in superposition
            q_mem = 1 - (1 - full["memory_basis_error"]) * (1 - p_t1) ** 4
            q_arb = 1 - (1 - full["arbitrary_state_error"]) * (1 - p_t1) ** 4
            u = baseline_illuminated(t_round)
            rows[f"{tk:g} K"] = {"t1_s": t1, "p_t1_per_cnot": p_t1,
                                 "Q_memory_basis_per_round": q_mem,
                                 "Q_arbitrary_per_round": q_arb, "U_matched_per_round": u,
                                 "Q_over_U_memory_basis": q_mem / u,
                                 "Q_per_second": q_mem / t_round, "U_per_second": u / t_round}
        out[f"{b} T"] = {"gate_duration_s": gate.duration_s, "alpha": gate.alpha,
                         "round_s": t_round, "coherent_gates_only": coh,
                         "with_readout_blocks": full, "temperatures": rows}
        print("D", b, f"round {t_round * 1e3:.2f} ms",
              f"mem {full['memory_basis_error']:.2e} arb {full['arbitrary_state_error']:.2e}",
              {k: f"{v['Q_over_U_memory_basis']:.2f}" for k, v in rows.items()}, flush=True)
    return out


def part_e() -> dict[str, Any]:
    tab = lp.site_table(2.5, 0.7)
    orbs = {ob["orbit"]: ob for ob in lp.orbit_summary(tab)}
    out = {}
    for orb in (1478, 1419, 904):
        ob = orbs[orb]
        mem = [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]
        a_row, b_row = mem[0].a()[2], mem[1].a()[2]
        dphi = math.atan2(a_row[1], a_row[0]) - math.atan2(b_row[1], b_row[0])
        for b in (0.5, 1.0):
            chan = nr.readout_channel(mem, o.Field(b))
            vals = []
            for a in np.linspace(0, 2 * math.pi, 73)[:-1]:
                psi = np.zeros(4, dtype=complex)
                psi[1], psi[2] = 1 / math.sqrt(2), np.exp(1j * a) / math.sqrt(2)
                r = (chan @ np.outer(psi, psi.conj()).reshape(-1)).reshape(4, 4)
                vals.append(1 - float(np.real(r[1, 1] + r[2, 2])))
            e01 = np.zeros(4, dtype=complex)
            e01[1] = 1
            r = (chan @ np.outer(e01, e01.conj()).reshape(-1)).reshape(4, 4)
            out[f"{orb}|{b} T"] = {
                "dphi_deg": math.degrees(dphi),
                "predicted_dark_phase_deg": (math.degrees(dphi) + 180) % 360,
                "found_dark_phase_deg": float(np.degrees(np.linspace(0, 2 * math.pi, 73)[
                    int(np.argmin(vals))])),
                "leak_min": min(vals), "leak_max": max(vals),
                "leak_mean_over_phase": float(np.mean(vals)),
                "leak_basis_state_01": 1 - float(np.real(r[1, 1] + r[2, 2])),
                "leak_phase0_state": vals[0]}
            print("E", orb, b, out[f"{orb}|{b} T"], flush=True)
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    quick = "--quick" in sys.argv
    parts = [a for a in sys.argv[1:] if a.startswith("part")] or ["partA", "partB", "partC",
                                                                   "partD", "partE"]
    t0 = time.time()
    out: dict[str, Any] = {}
    if "partE" in parts:
        out["dark_state_leakage"] = part_e()
    if "partD" in parts:
        out["nv_register"] = part_d()
    if "partA" in parts:
        out["frames_vs_stim_no_leakage"] = part_a(quick)
    if "partC" in parts:
        out["coherent_repetition"] = part_c(quick)
    if "partB" in parts:
        out["frames_vs_stim_with_repair"] = part_b(quick)
    out["runtime_s"] = time.time() - t0
    name = "independent_qec.json" if len(parts) == 5 else f"independent_qec_{'_'.join(parts)}.json"
    (OUT / name).write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
