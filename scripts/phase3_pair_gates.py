"""Phase III A1/A2: explicit gate and storage costs for protected 13C pairs (symmetric C3v pairs).

For representative symmetric pairs (|A_perp| from ~5 to ~60 kHz) at 0.5 T (100 ps timing grid)
and 1.0 T (25 ps), this computes:

1. **Joint CROT** on both members (pair_control.design_pair_crot): tau, N, duration, pulse count,
   design error, with a second data pair (|dA_zz| >= 8 kHz) as spectators. The control error is
   the process infidelity against the ideal-pulse design, with:
   - finite pulses (30 / 100 MHz Rabi);
   - 1 % amplitude drift;
   - quasi-static electron detuning of 0 / 100 / 300 kHz;
   - the timing grid.
2. **Selective unconditional rotation** (UROT, pi/2) of the pair by RF at its mS = -1 frequency
   with the electron parked in -1 (pair_control.rf_rotation). It takes the fastest Gaussian
   pulse whose crosstalk on the other pair is <= 1e-3. Its T1 exposure is the probability that
   the electron leaves -1 during the pulse. A jump detunes the target by A_zz and leaves it
   partly rotated: the error is about 1/2 x p_jump.
3. **T1 events during the CROT** (electron in superposition), from the event model.
4. **CNOT_e->pair = CROT + UROT**: the DFS-preserving controlled-X_L. Its total error and time.
5. **Matched storage baselines under continuous green light** (the Maurer protocol), single
   member vs pair, at k = 2.2e7 (the Maurer 10 mW calibration) and 1e8 /s, at 0.024 / 0.5 T:
   the 1/e time of the coherence and the pair's leakage rate. The 13C bath (~1 s, Maurer's
   saturation) is not in this optical model; it is added in the QEC budget.

Output: docs/phase3/data/pair_gates.json.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase3 import pair_control as pc

OUT = Path("docs/phase3/data")
GRIDS = {0.5: 1e-10, 1.0: 2.5e-11}


def representative_orbits(tab: lp.SiteTable, n: int = 10) -> list[dict[str, Any]]:
    orbs = [ob for ob in lp.orbit_summary(tab)
            if 5e3 <= abs(ob["a_zz_hz"]) <= 60e3 and ob["a_perp_hz"] >= 5e3 and ob["size"] >= 3]
    orbs.sort(key=lambda ob: ob["a_perp_hz"])
    idx = np.unique(np.linspace(0, len(orbs) - 1, n).round().astype(int))
    return [orbs[i] for i in idx]


def spectator_pair(tab: lp.SiteTable, target: dict[str, Any], min_sep: float = 8e3
                   ) -> dict[str, Any]:
    orbs = [ob for ob in lp.orbit_summary(tab)
            if 5e3 <= abs(ob["a_zz_hz"]) <= 60e3 and ob["a_perp_hz"] >= 5e3 and ob["size"] >= 3
            and abs(ob["a_zz_hz"] - target["a_zz_hz"]) >= min_sep]
    orbs.sort(key=lambda ob: abs(abs(ob["a_zz_hz"] - target["a_zz_hz"]) - min_sep))
    return orbs[0]


def members(tab: lp.SiteTable, ob: dict[str, Any]) -> list[o.Nucleus]:
    return [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]


def best_crot(mem: list[o.Nucleus], spec: list[o.Nucleus], fld: o.Field, grid: float
              ) -> pc.PairGate:
    best = None
    for order in (1, 3, 5):
        g = pc.design_pair_crot(mem, fld, spec, order=order, resolution=grid, scan=401)
        err = sum(g.design["member_error"]) + sum(g.design["spectator_error"])
        if best is None or err < best[0] - 1e-12 or (abs(err - best[0]) < 1e-9
                                                     and g.duration < best[1].duration):
            best = (err, g)
    assert best is not None
    return best[1]


def fastest_urot(mem: list[o.Nucleus], spec: list[o.Nucleus], fld: o.Field,
                 max_cross: float = 1e-3) -> dict[str, Any]:
    for rabi in (16e3, 8e3, 4e3, 2e3, 1e3, 0.5e3, 0.25e3):
        r = pc.rf_rotation(mem, spec, fld, math.pi / 2, rabi)
        if max(r["other_flip"]) <= max_cross:
            t1 = pc.t1_event_error(r["duration_s"], electron_in_superposition=False)
            return {"rf_rabi_hz": rabi, "duration_s": r["duration_s"],
                    "target_error": max(r["target_error"]), "crosstalk": max(r["other_flip"]),
                    "p_jump": t1["p_jump"], "error_t1": 0.5 * t1["p_jump"]}
    return {"rf_rabi_hz": None}


def storage(nuc: list[o.Nucleus], fld: o.Field, k: float) -> dict[str, float]:
    """1/e time of the coherence (single or pair-logical) and the pair leakage rate under
    continuous green light (exact hybrid generator, eigen-decomposition)."""
    cyc = o.ChargeCycle(excitation=k)
    hs = o.level_hamiltonians(nuc, fld, cyc)
    g = o.hybrid_generator(o.rate_matrix(cyc, laser=True), hs)
    w, v = np.linalg.eig(g)
    vinv = np.linalg.inv(v)
    d = 2 ** len(nuc)
    start = o.steady_state(o.rate_matrix(cyc, laser=True))
    if d == 2:
        rho = 0.5 * np.ones((2, 2), dtype=complex)
    else:
        rho = np.zeros((4, 4), dtype=complex)
        for a in (1, 2):
            for b in (1, 2):
                rho[a, b] = 0.5
    c0 = vinv @ o.stack(rho, start)
    times = np.logspace(-4, 2, 200)
    coh, leak = [], []
    for t in times:
        r = o.unstack(v @ (np.exp(w * t) * c0), d)
        coh.append(2 * abs(r[0, 1]) if d == 2 else 2 * abs(r[1, 2]))
        leak.append(0.0 if d == 2 else float(np.real(r[0, 0] + r[3, 3])))
    coh_a = np.array(coh)
    t_1e = math.inf
    for i in range(1, len(times)):
        if coh_a[i] < math.exp(-1) <= coh_a[i - 1]:
            t_1e = float(times[i])
            break
    leak_rate = float(leak[10] / times[10]) if d == 4 else 0.0
    return {"t_1e_s": t_1e, "leak_rate_per_s": leak_rate}


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    tab = lp.site_table(2.5, 0.7)
    reps = representative_orbits(tab)
    rows = []
    for ob in reps:
        spec_ob = spectator_pair(tab, ob)
        mem, spec = members(tab, ob), members(tab, spec_ob)
        row: dict[str, Any] = {"orbit": ob["orbit"], "a_zz_hz": ob["a_zz_hz"],
                               "a_perp_hz": ob["a_perp_hz"], "r_nm": ob["r_nm"],
                               "spectator_orbit": spec_ob["orbit"],
                               "spectator_a_zz_hz": spec_ob["a_zz_hz"], "fields": {}}
        for b_t, grid in GRIDS.items():
            fld = o.Field(b_t)
            g = best_crot(mem, spec, fld, grid)
            ctrl = {}
            for rabi in (30e6, 100e6):
                for det in (0.0, 1e5, 3e5):
                    ce = pc.control_error(mem, fld, g, pc.Pulses(rabi_hz=rabi, amp_error=0.01,
                                                                 detuning_hz=det,
                                                                 timing_resolution=grid))
                    key = f"rabi{rabi / 1e6:.0f}MHz_det{det / 1e3:.0f}kHz"
                    ctrl[key] = ce["process_infidelity"]
            t1c = pc.t1_event_error(g.duration, electron_in_superposition=True)
            ur = fastest_urot(mem, spec, fld)
            design = sum(g.design["member_error"]) + sum(g.design["spectator_error"])
            cnot_err = (design + ctrl["rabi30MHz_det100kHz"] + t1c["p_jump"]
                        + (ur.get("error_t1", 1.0) + ur.get("crosstalk", 0.0)
                           if ur.get("rf_rabi_hz") else 1.0))
            row["fields"][str(b_t)] = {
                "crot": {"tau_s": g.tau, "units": g.units, "duration_s": g.duration,
                         "pulses": g.pulses_count, "design_error": design,
                         "member_theta": g.design["member_theta"],
                         "spectator_error": g.design["spectator_error"], "control": ctrl,
                         "t1_p_jump": t1c["p_jump"], "t1_p_plus1": t1c["p_into_plus1"]},
                "urot": ur,
                "cnot_e_pair": {"error": cnot_err,
                                "duration_s": g.duration + ur.get("duration_s", math.nan)},
            }
        stor = {}
        for b_t in (0.024442, 0.5):
            for k in (2.2e7, 1e8):
                s1 = storage(mem[:1], o.Field(b_t), k)
                s2 = storage(mem, o.Field(b_t), k)
                stor[f"B{b_t:g}_k{k:g}"] = {"single_t1e_s": s1["t_1e_s"],
                                           "pair_t1e_s": s2["t_1e_s"],
                                           "pair_leak_rate_per_s": s2["leak_rate_per_s"]}
        row["storage_illuminated"] = stor
        rows.append(row)
        f05 = row["fields"]["0.5"]
        cr, ur = f05["crot"], f05["urot"]
        print(f"orbit {ob['orbit']} Azz {ob['a_zz_hz'] / 1e3:.1f} "
              f"Aperp {ob['a_perp_hz'] / 1e3:.1f} | 0.5T CROT {cr['duration_s'] * 1e6:.0f} us "
              f"err {cr['design_error']:.1e} T1 {cr['t1_p_jump']:.1e} | UROT "
              f"{ur.get('duration_s', math.nan) * 1e6:.0f} us "
              f"T1err {ur.get('error_t1', math.nan):.1e} | CNOT "
              f"{f05['cnot_e_pair']['error']:.2e} ({time.time() - t0:.0f} s)", flush=True)
    out = {"rows": rows, "grids_s": {str(k): v for k, v in GRIDS.items()},
           "runtime_s": time.time() - t0}
    (OUT / "pair_gates.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
