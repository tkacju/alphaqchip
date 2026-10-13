"""Phase IV, Task 3: validate the room-temperature protected memory (E1).

**Parts:**
1. **Register yield.**
   - Point-dipole baseline for the E1 window and broader windows.
   - Symmetry-preserving hyperfine-model errors (one factor per C3v orbit, 15 % and 30 %) and
     random contact terms.
   - Per-site symmetry breaking (strain, 0.1-3 %), against a 300 Hz protection tolerance.
   - 13C abundance 0.1-2 %.
   - The number of NVs to screen for 90 % success.
2. **Predicted E1 signals, site 1478 at 0.5 T** (exact readout-block channel):
   - ZQ coherence for the three reachable ZQ phases (0, 120, 240 degrees: the azimuth
     mechanism);
   - SQ coherence of the same nuclei;
   - code-space population and <Z_a Z_b> (leakage-sensitive tomography);
   - the phase-cycled ZQ extraction.
   The leakage per block as a function of the ZQ phase is the discriminating prediction.
3. **Systematics:** field tilt (0.5 and 1 degree), excitation rate (2.5e7-1e8 /s).
4. **Statistics:** the shots and time to separate the predicted ratio from the 0.1
   demonstration threshold and from "no protection" at 3 sigma.

Output: docs/phase4/data/e1.json.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase4 import e1_sequence as e1
from alphaqchip.phase4 import nv_register as nr

OUT = Path("docs/phase4/data")
WINDOWS = {"E1 window (|A_zz| 5-10, A_perp 5-12 kHz)": ((5e3, 10e3), (5e3, 12e3)),
           "broad (4-15, 4-15 kHz)": ((4e3, 15e3), (4e3, 15e3)),
           "any usable (3-60 kHz, A_perp >= 3 kHz)": ((3e3, 60e3), (3e3, 60e3))}
T_BLOCK = 200 * 2.5e-6


def part_yield() -> dict[str, Any]:
    tab = lp.site_table(2.5, 0.7)
    out: dict[str, Any] = {"baseline_point_dipole": {}, "model_error": {}, "symmetry_break": {},
                           "abundance": {}}
    for name, (zz, pp) in WINDOWS.items():
        out["baseline_point_dipole"][name] = e1.window_yield(tab, zz, pp)
    print("yield baseline", out["baseline_point_dipole"], flush=True)
    rng = np.random.default_rng(7)
    for sig, contact in ((0.15, 0.0), (0.3, 0.0), (0.15, 20e3), (0.3, 20e3)):
        vals: dict[str, list[float]] = {k: [] for k in WINDOWS}
        for _ in range(8):
            t2 = e1.perturbed_table(tab, rng, sig, contact)
            for name, (zz, pp) in WINDOWS.items():
                vals[name].append(e1.window_yield(t2, zz, pp, samples=2000))
        out["model_error"][f"sigma {sig:g}, contact {contact / 1e3:g} kHz"] = {
            k: {"mean": float(np.mean(v)), "min": float(np.min(v)), "max": float(np.max(v))}
            for k, v in vals.items()}
        print("yield model error", sig, contact, {k: round(float(np.mean(v)), 3)
                                                   for k, v in vals.items()}, flush=True)
    for br in (1e-3, 1e-2, 3e-2):
        t2 = e1.perturbed_table(tab, rng, 0.0, 0.0, break_rel=br)
        out["symmetry_break"][f"{br:g}"] = {k: e1.window_yield(t2, zz, pp, samples=2000)
                                            for k, (zz, pp) in WINDOWS.items()}
    for c in (0.001, 0.005, 0.011, 0.02):
        zz, pp = WINDOWS["E1 window (|A_zz| 5-10, A_perp 5-12 kHz)"]
        out["abundance"][f"{c:g}"] = e1.window_yield(tab, zz, pp, c=c, samples=4000)
    allv = [out["baseline_point_dipole"]["E1 window (|A_zz| 5-10, A_perp 5-12 kHz)"]]
    for v in out["model_error"].values():
        allv += [v["E1 window (|A_zz| 5-10, A_perp 5-12 kHz)"]["min"],
                 v["E1 window (|A_zz| 5-10, A_perp 5-12 kHz)"]["max"]]
    broad = out["baseline_point_dipole"]["broad (4-15, 4-15 kHz)"]
    out["screening"] = {
        "yield_range_E1_window": [min(allv), max(allv)],
        "NVs_for_90pct": {"at_min_yield": e1.screening(min(allv)),
                          "at_baseline": e1.screening(allv[0]),
                          "at_max_yield": e1.screening(max(allv)),
                          "broad_window": e1.screening(broad)},
        "hours_per_NV_assumed": [2.0, 6.0]}
    return out


def part_signals() -> dict[str, Any]:
    tab = lp.site_table(2.5, 0.7)
    orbs = {ob["orbit"]: ob for ob in lp.orbit_summary(tab)}
    ob = orbs[1478]
    mem = [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]]
    a_row, b_row = mem[0].a()[2], mem[1].a()[2]
    dphi = math.atan2(a_row[1], a_row[0]) - math.atan2(b_row[1], b_row[0])
    out: dict[str, Any] = {"site": 1478, "a_zz_hz": ob["a_zz_hz"], "a_perp_hz": ob["a_perp_hz"],
                           "dphi_deg": math.degrees(dphi), "field_t": 0.5}
    ms = (0, 1, 2, 5, 10, 20, 50, 100, 200, 400)
    curves: dict[str, Any] = {}
    chans = {br: nr.readout_channel(mem, o.Field(0.5), branch=br) for br in ("flip", "no_flip")}
    for br, chan in chans.items():
        for a_deg in (0.0, 120.0, 240.0):
            rows = []
            for m in ms:
                obs = e1.observables(e1.apply_blocks(chan, e1.prepared_state(
                    0.8, 0.0, math.radians(a_deg)), m))
                rows.append({"M": m, **obs})
            curves[f"{br}|zq_phase_{a_deg:g}"] = rows
    out["curves"] = curves
    chan = chans["flip"]

    def rate(rows: list[dict[str, float]], key: str, m: int) -> float:
        x0 = rows[0][key]
        xm = next(r[key] for r in rows if r["M"] == m)
        return -math.log(max(xm, 1e-12) / x0) / m

    rates = {}
    for k, rows in curves.items():
        rates[k] = {"zq_rate_per_block": rate(rows, "zq", 100),
                    "sq_rate_per_block": rate(rows, "sq", 5)}
        rates[k]["ratio_zq_to_sq"] = rates[k]["zq_rate_per_block"] / rates[k]["sq_rate_per_block"]
    out["rates"] = rates
    out["phase_cycling"] = {f"M={m}": e1.phase_cycle_zq(chan, 0.8, m) for m in (0, 50)}
    # systematics: tilt, excitation rate
    sysm = {}
    for label, fld, exc in (("tilt 0.5 deg", o.Field(0.5, math.radians(0.5)), 5e7),
                            ("tilt 1 deg", o.Field(0.5, math.radians(1.0)), 5e7),
                            ("k 2.5e7", o.Field(0.5), 2.5e7), ("k 1e8", o.Field(0.5), 1e8)):
        cyc = replace(o.ChargeCycle(), excitation=exc)
        hs = o.level_hamiltonians(mem, fld, cyc)
        chans = []
        for flips in (True, False):
            blk = o.ReadoutBlock(repetitions=200, t_laser=1e-6, t_wait=0.5e-6, t_mw=1e-6,
                                 flips=flips)
            chans.append(o.nuclear_channel(o.block_propagator(cyc, hs, blk), 4,
                                           o.ground_start()))
        ch = chans[0]  # the "flip" exposure protocol
        r0 = [{"M": m, **e1.observables(e1.apply_blocks(ch, e1.prepared_state(0.8, 0.0), m))}
              for m in (0, 5, 100)]
        sysm[label] = {"zq_rate_per_block": rate(r0, "zq", 100),
                       "sq_rate_per_block": rate(r0, "sq", 5)}
        sysm[label]["ratio"] = sysm[label]["zq_rate_per_block"] / sysm[label]["sq_rate_per_block"]
    out["systematics"] = sysm
    # statistics: ZQ at M = 100 against the threshold model (per-block ZQ loss 0.1 x SQ)
    ro = e1.Readout()
    zq0 = curves["flip|zq_phase_0"][0]["zq"]
    zq100 = next(r["zq"] for r in curves["flip|zq_phase_0"] if r["M"] == 100)
    sq_rate = rates["flip|zq_phase_0"]["sq_rate_per_block"]
    zq100_thr = zq0 * math.exp(-0.1 * sq_rate * 100)
    sep = (zq100 - zq100_thr) / zq0  # in units of the M = 0 signal
    sigma_needed = sep / 3.0  # 3 sigma on the normalised signal
    # the normalised observable XX + YY has amplitude ~ 2 * 2 zq; mapped to a +-1 observable
    amp = 4 * zq0
    shots = e1.shots_for(sigma_needed * amp / math.sqrt(2), ro)
    t_shot = 3e-6 + 200e-6 + 50e-6 + 100 * T_BLOCK + 1.2e-3
    out["statistics"] = {"zq_M100_predicted_over_M0": zq100 / zq0,
                         "zq_M100_threshold_over_M0": zq100_thr / zq0,
                         "shots_per_phase_point": shots, "phase_points": 4,
                         "time_per_setting_h": 4 * shots * t_shot / 3600,
                         "readout": ro.__dict__,
                         "with_SIL_n0_0.1_h": 4 * e1.shots_for(sigma_needed * amp / math.sqrt(2),
                                                                 replace(ro, n0=0.1))
                         * t_shot / 3600}
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out = {"signals": part_signals()}
    print("signals done", json.dumps(out["signals"]["rates"], default=float)[:600], flush=True)
    out["yield"] = part_yield()
    out["runtime_s"] = time.time() - t0
    (OUT / "e1.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
