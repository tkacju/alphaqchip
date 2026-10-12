"""Phase III A0 + A3 x A5: single 13C vs protected 13C pair under explicit NV optical readout, on
real lattice sites.

**A0, the Phase II what-if reproduced.** For A_perp = 0 the pair's logical phase is the scalar
coupling A1 - A2. So the new model with the old 5-level optical cycle must reproduce Phase II's
back-action scale ((A1 - A2)/A)^2. It is checked against the scalar characteristic function of
alphaqchip.spin.nv_photophysics.

**Readout blocks.** These are designed to repolarise the electron each repetition:
- a 1 us MW (nuclear-selective) pulse, a 1 us laser, a 0.5 us dark wait;
- 200 / 2000 / 20000 repetitions (100x / 10x / 1x Dréau photon collection);
- excitation 2.5e7, 5e7 or 1e8 /s. The calibrations (Maurer 10 mW: 2.2e7; Unden: ~1e7) bracket
  the low end; readout is normally run near saturation (~7e7).

**Sites:**
- **Symmetric pairs (class S):** two members of one C3v orbit, from every orbit in the data
  window (|A_zz| 5-60 kHz, |A_perp| >= 5 kHz).
- **Accidental pairs (class A):** different orbits with |dA_zz| <= 0.5 kHz in the point-dipole
  model and an |A_perp| ratio >= 1.25 (the addressing handle). The true dA of such pairs is
  uncertain by ~0.1-1 kHz beyond the point dipole; their protection is reported for the
  point-dipole dA and for dA = 0.3 kHz.

**Outputs per case:**
- single nucleus: 1 - coherence, population flip;
- pair: 1 - logical coherence, leakage out of {|01>, |10>}, logical flip.

Both readout branches (flip / no flip) are averaged; fields 0.2 / 0.5 / 1.0 T along the NV axis.

Output: docs/phase3/data/pair_memory.json.
"""

from __future__ import annotations

import json
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.spin.nv_photophysics import OpticalCycle, readout_coherence

OUT = Path("docs/phase3/data")
FIELDS = (0.2, 0.5, 1.0)
EXCITATIONS = (2.5e7, 5e7, 1e8)
REPS = (200, 2000, 20000)
BLOCK = o.ReadoutBlock(repetitions=200, t_laser=1.0e-6, t_wait=0.5e-6, t_mw=1.0e-6)


def averaged(nuclei: list[o.Nucleus], fld: o.Field, cyc: o.ChargeCycle,
             blk: o.ReadoutBlock) -> dict[str, float]:
    r = o.readout_memory(nuclei, fld, cyc, blk, 1)
    keys = r["flip"].keys()
    return {k: 0.5 * (r["flip"][k] + r["no_flip"][k]) for k in keys if k != "phase_rad"}


def a0_reproduction() -> dict[str, Any]:
    """Pair with A_perp = 0 vs the scalar model at the same rates (5-level Robledo cycle, no
    charge states, no relaxation): logical coherence must equal |E exp(i (A1-A2) X)|."""
    rows = []
    cyc5 = OpticalCycle(excitation=5e7)
    cyc = o.ChargeCycle(excitation=5e7, sigma_ion=0.0, sigma_rec=1.0, t1=0.0)
    for a1, a2 in ((20e3, 20e3), (20e3, 18e3), (20e3, 14e3), (20e3, 0.0)):
        n1 = o.Nucleus((0, 0, 1.0), tensor=((0, 0, 0), (0, 0, 0), (0, 0, a1)))
        n2 = o.Nucleus((0, 0, -1.0), tensor=((0, 0, 0), (0, 0, 0), (0, 0, a2)))
        blk = o.ReadoutBlock(repetitions=200, t_laser=1e-6, t_wait=0.0, t_mw=0.0)
        new = []
        old = []
        for flips in (True, False):
            r = o.readout_memory([n1, n2], o.Field(0.5), cyc, replace(blk, flips=flips), 1,
                                 include_nn=False)
            new.append(r["flip" if flips else "no_flip"]["coherence"])
            old.append(abs(readout_coherence(cyc5, a1 - a2, 200, 1e-6, flips)))
        rows.append({"a1_hz": a1, "a2_hz": a2, "new_model": new, "scalar_phase2": old,
                     "max_abs_diff": float(np.max(np.abs(np.array(new) - np.array(old))))})
    return {"rows": rows, "note": "new model with charge states and relaxation switched off"}


def symmetric_pairs(tab: lp.SiteTable) -> list[dict[str, Any]]:
    orbs = [ob for ob in lp.orbit_summary(tab)
            if 5e3 <= abs(ob["a_zz_hz"]) <= 60e3 and ob["a_perp_hz"] >= 5e3 and ob["size"] >= 3]
    return orbs


def accidental_pairs(tab: lp.SiteTable, max_da: float = 0.5e3, min_ratio: float = 1.25,
                     limit: int = 40) -> list[lp.PairCandidate]:
    pairs = lp.find_pairs(tab, max_d_a_zz=max_da, max_perp_ratio=4.0)
    acc = [p for p in pairs if not p.same_orbit and p.perp_ratio >= min_ratio]
    acc.sort(key=lambda p: (p.d_a_zz, -min(p.a_perp)))
    # one representative per (orbit_i, orbit_j) combination
    seen: set[tuple[int, int]] = set()
    out = []
    for p in acc:
        key = tuple(sorted((int(tab.orbit[p.i]), int(tab.orbit[p.j]))))
        if key in seen:
            continue
        seen.add(key)  # type: ignore[arg-type]
        out.append(p)
        if len(out) >= limit:
            break
    return out


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    out: dict[str, Any] = {"block": {"t_mw_s": BLOCK.t_mw, "t_laser_s": BLOCK.t_laser,
                                     "t_wait_s": BLOCK.t_wait}}
    out["a0_reproduction"] = a0_reproduction()
    print("A0", [round(r["max_abs_diff"], 8) for r in out["a0_reproduction"]["rows"]], flush=True)
    tab = lp.site_table(2.5, 0.7)
    sym = symmetric_pairs(tab)
    out["symmetric_orbits"] = len(sym)
    rows = []
    for fld_t in FIELDS:
        for k in EXCITATIONS:
            cyc = o.ChargeCycle(excitation=k)
            for reps in REPS:
                blk = replace(BLOCK, repetitions=reps)
                for ob in sym:
                    i, j = ob["sites"][0], ob["sites"][1]
                    ni = o.Nucleus(tuple(tab.positions_nm[i]))
                    nj = o.Nucleus(tuple(tab.positions_nm[j]))
                    s = averaged([ni], o.Field(fld_t), cyc, blk)
                    p = averaged([ni, nj], o.Field(fld_t), cyc, blk)
                    rows.append({"class": "S", "orbit": ob["orbit"], "size": ob["size"],
                                 "r_nm": ob["r_nm"], "a_zz_hz": ob["a_zz_hz"],
                                 "a_perp_hz": ob["a_perp_hz"], "field_t": fld_t,
                                 "excitation": k, "repetitions": reps,
                                 "single_loss": 1 - s["coherence"], "single_flip": s["flip"],
                                 "pair_loss": 1 - p["coherence"], "pair_leakage": p["leakage"],
                                 "pair_logical_flip": p["logical_flip"]})
            print(f"S B={fld_t} k={k:g} done ({time.time() - t0:.0f} s)", flush=True)
    out["symmetric"] = rows
    acc = accidental_pairs(tab)
    rows = []
    for fld_t in FIELDS:
        for k in EXCITATIONS:
            cyc = o.ChargeCycle(excitation=k)
            for reps in (200, 2000):
                blk = replace(BLOCK, repetitions=reps)
                for pc in acc:
                    ni = o.Nucleus(tuple(tab.positions_nm[pc.i]))
                    nj = o.Nucleus(tuple(tab.positions_nm[pc.j]))
                    s = averaged([ni], o.Field(fld_t), cyc, blk)
                    p = averaged([ni, nj], o.Field(fld_t), cyc, blk)
                    # sensitivity: impose dA = 0.3 kHz on top of the point dipole (member j)
                    tj = nj.a().copy()
                    tj[2, 2] = ni.a()[2, 2] + 0.3e3 * (1 if tj[2, 2] >= ni.a()[2, 2] else -1)
                    nj3 = o.Nucleus(nj.position_nm, tensor=tuple(map(tuple, tj)))
                    p3 = averaged([ni, nj3], o.Field(fld_t), cyc, blk)
                    rows.append({"class": "A", "sites": [pc.i, pc.j], "a_zz_hz": list(pc.a_zz),
                                 "a_perp_hz": list(pc.a_perp), "d_a_zz_hz": pc.d_a_zz,
                                 "perp_ratio": pc.perp_ratio, "separation_nm": pc.separation_nm,
                                 "field_t": fld_t, "excitation": k, "repetitions": reps,
                                 "single_loss": 1 - s["coherence"], "single_flip": s["flip"],
                                 "pair_loss": 1 - p["coherence"], "pair_leakage": p["leakage"],
                                 "pair_loss_dA_0.3kHz": 1 - p3["coherence"]})
            print(f"A B={fld_t} k={k:g} done ({time.time() - t0:.0f} s)", flush=True)
    out["accidental"] = rows
    out["accidental_count_scanned"] = len(acc)
    out["runtime_s"] = time.time() - t0
    (OUT / "pair_memory.json").write_text(json.dumps(out, indent=1, default=float))
    print(f"done {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
