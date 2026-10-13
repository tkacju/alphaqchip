"""Phase IV, Task 2: an independent audit of the room-temperature NV control no-go.

**Parts:**
1. **Axis mismatch.**
   - The two members of a C3v pair rotate about axes rotated by their hyperfine azimuth
     difference (exact DD unitaries).
   - Phase III's CNOT_e->pair (CROT + common-axis RF UROT) is checked at its best RF axis,
     order and frame wait.
   - A DD-only CNOT (a DD block with the electron parked, a frame wait, the same block with the
     electron in superposition) is checked the same way.
2. **Controllability.**
   - Commutant dimension (a robust symmetry test) and Lie closure for the electron
     {0, -1} (x) pair, true and with equalised hyperfine tensors.
   - The commutant test for the full electron {0, -1, +1} (x) 14N (x) pair system, with MW on
     both electron transitions and RF on 13C and 14N.
3. **Interaction-cost bounds for every symmetric orbit.**
   - t >= 1 / (2 A_eff) (single-quantum electron qubit) or 1 / (4 A_eff) (double-quantum),
     for any local control.
   - The T1 floor per gate and a lower bound on the phase-flip code's round error against
     Maurer's measured memory at matched time, at 300-77 K.
   - The smallest change that flips the 300 K result.
4. **Azimuth-based Z_L.** Z_L(2 dphi) from a parked DD pi rotation and an RF pi;
   controlled-Z_L(4 dphi) from two DD-only CNOTs and two RF pi pulses.
5. **Two independent optimal-control solvers** for site 1478 at 0.5 T: GRAPE (exact
   gradients, L-BFGS-B) and CRAB (Fourier basis, Nelder-Mead). Bounds: MW Rabi <= 20 MHz,
   RF Rabi <= 20 kHz.

Output: docs/phase4/data/nv_control.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.linalg import expm

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase3 import pair_control as pc
from alphaqchip.phase4 import nv_control as nc
from alphaqchip.spin import nv_relaxation

OUT = Path("docs/phase4/data")
P3 = Path("docs/phase3/data")
TEMPS = (300.0, 200.0, 150.0, 120.0, 100.0, 77.0)
T_BLOCK = 200 * (1e-6 + 1e-6 + 0.5e-6)  # Phase III readout block (200 repetitions)


def rf_pair(theta: float, phi: float) -> np.ndarray:
    sx = np.array([[0, 0.5], [0.5, 0]])
    sy = np.array([[0, -0.5j], [0.5j, 0]])
    r = expm(-1j * theta * (math.cos(phi) * sx + math.sin(phi) * sy))
    return np.kron(r, r)


def full(b0: np.ndarray, b1: np.ndarray) -> np.ndarray:
    d = b0.shape[0]
    u = np.zeros((2 * d, 2 * d), dtype=complex)
    u[:d, :d] = b0
    u[d:, d:] = b1
    return u


def members(tab: lp.SiteTable, ob: dict[str, Any]) -> list[o.Nucleus]:
    return [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]


def azimuth_difference(mem: list[o.Nucleus]) -> float:
    a, b = mem[0].a()[2], mem[1].a()[2]
    d = math.degrees(math.atan2(a[1], a[0]) - math.atan2(b[1], b[0]))
    return (d + 180.0) % 360.0 - 180.0


def part1(tab: lp.SiteTable, orbs: dict[int, dict[str, Any]]) -> list[dict[str, Any]]:
    rows = []
    gates = json.loads((P3 / "pair_gates.json").read_text())["rows"]
    for row in gates:
        ob = orbs[row["orbit"]]
        mem = members(tab, ob)
        for b_t, fr in row["fields"].items():
            fld = o.Field(float(b_t))
            cr = fr["crot"]
            u = pc.dd_unitary(mem, fld, cr["tau_s"], cr["units"],
                              pc.Pulses(finite=False, timing_resolution=0.0, sequence="CPMG"))
            b = pc.branch_blocks(u, 4)
            h0n = np.asarray(o.level_hamiltonians(mem, fld, o.ChargeCycle())[o.G0])
            lar = abs(o.GAMMA_N["13C"]) * fld.tesla
            best3 = 0.0
            for tw in np.linspace(0.0, 1.0 / lar, 49):
                w = np.asarray(expm(-1j * 2 * math.pi * h0n * tw))
                for phi in np.linspace(0.0, 2 * math.pi, 73):
                    for th in (math.pi / 2, -math.pi / 2):
                        r = rf_pair(th, phi)
                        best3 = max(best3, nc.cnot_fidelity(full(b["00"] @ w @ r, b["11"] @ w @ r)),
                                    nc.cnot_fidelity(full(r @ w @ b["00"], r @ w @ b["11"])))
            dd = nc.dd_only_cnot(mem, fld, cr["tau_s"], cr["units"], waits=193)
            rows.append({"orbit": row["orbit"], "field_t": float(b_t), "a_zz_hz": row["a_zz_hz"],
                         "a_perp_hz": row["a_perp_hz"], "dphi_deg": azimuth_difference(mem),
                         "phase3_cnot_reported_error": fr["cnot_e_pair"]["error"],
                         "phase3_crot_duration_s": cr["duration_s"],
                         "phase3_construction_fidelity_ideal_pulses": best3,
                         "dd_only_fidelity_ideal_pulses": dd["fidelity"],
                         "dd_only_duration_s": dd["duration_s"], "dd_only_parked": dd["parked_in"]})
            print("P1", row["orbit"], b_t, f"dphi {rows[-1]['dphi_deg']:.1f}",
                  f"P3 {best3:.4f} DD {dd['fidelity']:.4f}", flush=True)
    return rows


def part2(tab: lp.SiteTable, orbs: dict[int, dict[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    zl = np.kron(np.eye(2), np.diag([0, 1, -1, 0]).astype(complex))
    fld = o.Field(0.5)
    for orb in (1478, 904, 1419):
        ob = orbs[orb]
        mem = members(tab, ob)
        eq = [mem[0], o.Nucleus(tuple(tab.positions_nm[ob["sites"][1]]),
                                tensor=tuple(map(tuple, mem[0].a())))]
        for label, nuc in (("true", mem), ("hyperfine-equalised", eq)):
            ps = nc.pair_system(nuc, fld, include_nn=False)
            for ctrl, gens in (("MW+RF", [ps.h0, ps.hx, ps.hy, ps.hrf]),
                               ("MW only", [ps.h0, ps.hx, ps.hy]),
                               ("RF only", [ps.h0, ps.hrf])):
                cm = nc.commutant_dimension(gens)
                la = nc.dynamical_lie_algebra(gens, tol=1e-8)
                out[f"{orb}|{label}|{ctrl}"] = {
                    "commutant_dimension": cm["commutant_dimension"],
                    "lie_dimension_closure": la["dimension"], "full_su": la["full_su"],
                    "z_l_residual": nc.in_algebra(la["basis"], zl)}
    # the full electron {0,-1,+1} x 14N x pair system: commutant test
    ob = orbs[1478]
    mem = members(tab, ob)
    hs = o.level_hamiltonians(mem, fld, o.ChargeCycle(), include_nn=False)
    d = 4
    i1 = np.eye(3)
    nz = np.diag([1.0, 0.0, -1.0])
    nx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / math.sqrt(2)
    p_n, a_n, gn = -4.945e6, -2.162e6, 3.077e6 * 0.5  # 14N quadrupole, A_par, Larmor at 0.5 T
    e_levels = (0.0, -1.0, 1.0)
    big = np.zeros((3 * 3 * d, 3 * 3 * d), dtype=complex)
    for k, m in enumerate(e_levels):
        pe = np.zeros((3, 3))
        pe[k, k] = 1.0
        hnuc = (np.asarray(hs[(o.G0, o.GM, o.GP)[k]]))
        hn14 = p_n * nz @ nz - gn * nz + m * a_n * nz
        big += np.kron(pe, np.kron(hn14, np.eye(d)) + np.kron(i1, hnuc))
        if m == 1.0:  # +1 is ~2 gamma B away: a static offset in the 0<->-1 rotating frame
            big += np.kron(pe, 2.8e9 * np.eye(3 * d))
    def ep(a: int, b: int) -> np.ndarray:
        x = np.zeros((3, 3), dtype=complex)
        x[a, b] = x[b, a] = 0.5
        return np.kron(x, np.eye(3 * d))
    def epy(a: int, b: int) -> np.ndarray:
        x = np.zeros((3, 3), dtype=complex)
        x[a, b], x[b, a] = -0.5j, 0.5j
        return np.kron(x, np.eye(3 * d))
    ps = nc.pair_system(mem, fld, include_nn=False)
    rf13 = np.kron(np.eye(3), np.kron(i1, ps.hrf[:d, :d]))
    rf14 = np.kron(np.eye(3), np.kron(nx, np.eye(d)))
    cm_full = nc.commutant_dimension([big, ep(0, 1), epy(0, 1), ep(0, 2), epy(0, 2), rf13, rf14])
    out["electron{0,-1,+1} x 14N x pair (36-dim), MW both transitions + RF 13C + RF 14N"] = {
        "commutant_dimension": cm_full["commutant_dimension"]}
    print("P2 done", flush=True)
    return out


def part3(orbs: dict[int, dict[str, Any]]) -> dict[str, Any]:
    """Per-gate T1 floor at the interaction bound for every symmetric orbit and temperature,
    against a per-gate budget: the round's four entangling gates may cost at most the matched
    memory over a Phase III round (U ~ 6.6e-4 to 1.3e-3 for 2.7-5 ms), i.e. ~2.5e-4 per gate.
    The sites that meet the gate budget are then filtered by their readout leakage per block
    (Phase III, 0.5 T, k = 5e7, 200 repetitions) against the same budget."""
    mem = json.loads((P3 / "pair_memory.json").read_text())["symmetric"]
    rows = [r for r in mem if r["field_t"] == 0.5 and r["repetitions"] == 200
            and r["excitation"] == 5e7]
    budget = 2.5e-4
    per_t: dict[str, Any] = {"per_gate_budget": budget}
    for tk in TEMPS:
        t1 = nv_relaxation.t1(tk)
        res = {}
        for dq in (False, True):
            floors = []
            for r in rows:
                t_min = nc.interaction_bound(r["a_zz_hz"], r["a_perp_hz"], dq)
                floors.append((nc.t1_floor(t_min, t1, double_quantum=dq), r["pair_leakage"],
                               r["orbit"], t_min))
            meet = [f for f in floors if f[0] <= budget]
            both = [f for f in meet if f[1] <= budget]
            best = min(floors)
            res["double_quantum" if dq else "single_quantum"] = {
                "best_floor": best[0], "best_orbit": best[2], "best_t_min_s": best[3],
                "best_leak_per_block": best[1], "n_sites_meeting_gate_budget": len(meet),
                "n_sites_meeting_gate_and_leakage_budget": len(both), "n_sites": len(floors),
                "min_leak_among_gate_ok": min((f[1] for f in meet), default=None)}
        per_t[f"{tk:g} K"] = {"t1_s": t1, **res}
        print("P3", tk, res["single_quantum"]["n_sites_meeting_gate_budget"],
              res["double_quantum"]["n_sites_meeting_gate_budget"],
              res["single_quantum"]["n_sites_meeting_gate_and_leakage_budget"],
              res["double_quantum"]["n_sites_meeting_gate_and_leakage_budget"], flush=True)
    # smallest single change at 300 K: the T1 factor that brings the best (strongest) site's
    # floor to the budget, and that site's leakage reduction needed (field factor = sqrt)
    t1 = nv_relaxation.t1(300.0)
    out = {}
    for dq in (False, True):
        best = None
        for r in rows:
            t_min = nc.interaction_bound(r["a_zz_hz"], r["a_perp_hz"], dq)
            fl = nc.t1_floor(t_min, t1, double_quantum=dq)
            need_t1 = fl / budget  # floor ~ linear in 1/T1 at small floors
            need_leak = r["pair_leakage"] / budget
            cost = max(need_t1, 1.0) * max(need_leak, 1.0)
            if best is None or cost < best["joint_factor"]:
                best = {"orbit": r["orbit"], "t_min_s": t_min, "T1_factor": need_t1,
                        "leakage_reduction_factor": need_leak,
                        "field_factor (leak ~ 1/B^2)": math.sqrt(max(need_leak, 1.0)),
                        "joint_factor": cost}
        out["double_quantum" if dq else "single_quantum"] = best
    per_t["smallest_change_300K"] = out
    return per_t


def part4(tab: lp.SiteTable, orbs: dict[int, dict[str, Any]]) -> list[dict[str, Any]]:
    gates = {r["orbit"]: r for r in json.loads((P3 / "pair_gates.json").read_text())["rows"]}
    out = []
    for orb in (1419, 904, 1478):
        ob = orbs[orb]
        mem = members(tab, ob)
        fld = o.Field(0.5)
        cr = gates[orb]["fields"]["0.5"]["crot"]
        u = pc.dd_unitary(mem, fld, cr["tau_s"], cr["units"],
                          pc.Pulses(finite=False, timing_resolution=0.0, sequence="CPMG"))
        b = pc.branch_blocks(u, 4)
        h0n = np.asarray(o.level_hamiltonians(mem, fld, o.ChargeCycle())[o.G0])
        dd = nc.dd_only_cnot(mem, fld, cr["tau_s"], cr["units"], waits=193)
        w = np.asarray(expm(-1j * 2 * math.pi * h0n * dd["wait_s"]))
        first = b["00"] if dd["parked_in"] == "0" else b["11"]
        c_u = full(b["00"] @ w @ first, b["11"] @ w @ first)  # controlled-X_L(dphi)
        x0 = np.kron(np.eye(2), rf_pair(math.pi, 0.0))
        seq = c_u @ x0 @ c_u @ x0
        sub = [0 * 4 + 1, 0 * 4 + 2, 4 + 1, 4 + 2]
        blk = seq[np.ix_(sub, sub)]
        # controlled phase angle on the code space in the controlled branch, relative to the other
        a0, a1 = blk[0:2, 0:2], blk[2:4, 2:4]
        rel = a1 @ np.linalg.inv(a0) if abs(np.linalg.det(a0)) > 1e-6 else a1
        ev = np.linalg.eigvals(rel / np.sqrt(np.linalg.det(rel)))
        theta = float(abs(np.angle(ev[0]) - np.angle(ev[1])))
        leak = 1 - float(np.sum(np.abs(blk) ** 2)) / 4
        out.append({"orbit": orb, "dphi_deg": azimuth_difference(mem),
                    "controlled_z_angle_deg": math.degrees(theta), "target_for_cz_deg": 180.0,
                    "predicted_4dphi_deg": (4 * azimuth_difference(mem)) % 360,
                    "code_space_leakage": leak,
                    "duration_s": 2 * dd["duration_s"] + 2 * 507e-6})  # RF pi at 2 kHz
        print("P4", out[-1], flush=True)
    return out


def part5(tab: lp.SiteTable, orbs: dict[int, dict[str, Any]], quick: bool) -> dict[str, Any]:
    """GRAPE (DD-seeded) and CRAB for the syndrome-extraction map of site 1478 at 0.5 T
    (electron starting in 0): |0>|c> -> (|0>|c> + |-1> X_L|c>) / sqrt2. No spectator (an
    optimistic restriction: real gates must also leave the other nuclei alone)."""
    from alphaqchip.spin.nv_dd_gates import resonance_tau

    ob = orbs[1478]
    mem = members(tab, ob)
    fld = o.Field(0.5)
    ps = nc.pair_system(mem, fld, include_nn=False)
    lar = abs(o.GAMMA_N["13C"]) * fld.tesla
    tau1 = resonance_tau(-mem[0].a_par, mem[0].a_perp, lar, 1)
    w, cols = nc.syndrome_isometry(0.0)
    out: dict[str, Any] = {"site": 1478, "bound_sq_s": nc.interaction_bound(ob["a_zz_hz"],
                                                                            ob["a_perp_hz"]),
                           "dd_first_order_tau_s": tau1, "mw_max_hz": 20e6, "rf_max_hz": 20e3,
                           "target": "syndrome-extraction isometry, electron starts in 0",
                           "grape": [], "crab": []}
    dt = 5e-9
    for t_total in ((80e-6, 160e-6) if quick else (80e-6, 120e-6, 160e-6, 240e-6)):
        seed_ctrl = nc.dd_seed(ps, t_total, dt, tau1, 20e6)
        f_seed = nc.gate_fidelity_fixed(nc.propagate(ps, *seed_ctrl, dt), 2, w, cols)
        for label, init in (("DD seed", seed_ctrl), ("random", None)):
            t0 = time.time()
            r = nc.grape(ps, t_total, dt, 20e6, 20e3, init=init, iters=40 if quick else 150,
                         seed=3, target=w, inputs=cols)
            out["grape"].append({k: v for k, v in r.items() if k != "x"} | {
                "init": label, "seed_fidelity": f_seed if init is not None else None,
                "runtime_s": time.time() - t0})
            print("GRAPE", t_total, label, f"seed {f_seed:.4f}" if init is not None else "",
                  round(r["fidelity"], 5), r["iterations"], f"{time.time() - t0:.0f}s",
                  flush=True)
        t0 = time.time()
        r = nc.crab(ps, t_total, dt, 20e6, 20e3, n_freq=6, iters=300 if quick else 1500,
                    target=w, inputs=cols)
        out["crab"].append(r | {"runtime_s": time.time() - t0})
        print("CRAB", t_total, round(r["fidelity"], 5), f"{time.time() - t0:.0f}s", flush=True)
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    quick = "--quick" in sys.argv
    tab = lp.site_table(2.5, 0.7)
    orbs = {ob["orbit"]: ob for ob in lp.orbit_summary(tab)}
    out: dict[str, Any] = {}
    parts = [a for a in sys.argv[1:] if a.startswith("part")] or ["part1", "part2", "part3",
                                                                   "part4", "part5"]
    if "part1" in parts:
        out["axis_mismatch"] = part1(tab, orbs)
    if "part2" in parts:
        out["controllability"] = part2(tab, orbs)
    if "part3" in parts:
        out["interaction_bounds"] = part3(orbs)
    if "part4" in parts:
        out["azimuth_z_l"] = part4(tab, orbs)
    if "part5" in parts:
        out["optimal_control"] = part5(tab, orbs, quick)
    out["runtime_s"] = time.time() - t0
    name = "nv_control.json" if len(parts) == 5 else f"nv_control_{'_'.join(parts)}.json"
    (OUT / name).write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
