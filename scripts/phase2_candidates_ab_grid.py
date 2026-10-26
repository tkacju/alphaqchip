"""Phase II, candidates A and B, second pass: readout back-action as the room-temperature limit.

**Why a second pass.** The first pass (phase2_candidates_ab.py) showed two things:
- For the NV with a 5 ms readout, the round error barely depends on T1 (6 ms to 1 s). Readout
  back-action on the data dominates.
- For PL6, zero back-action (the PR #12 choice when its photophysics is unknown) is unphysical
  for strongly coupled data: one optical cycle moves the electron between levels on a
  ~100 ns scale, a phase of ~2 pi x 10 MHz x 100 ns for a 10 MHz nucleus.

**This pass:**
1. **PL6 with the NV optical-cycle model as a labelled back-action proxy.** Strong (10 MHz) and
   weak (50 kHz) data, 1-300 readout repetitions.
2. **An NV design grid at 300 K** (T1 = 5.4 ms, Cambria fit):
   - data coupling A in {5, 10, 20, 50} kHz;
   - readout repetitions in {200, 2000, 20000} at 6 us each, with errors {3, 2, 1} %, i.e.
     100x / 10x / 1x Dréau's photon collection (what-ifs, except 20000, which is Dréau's
     repetition count);
   - initialisation leakage p+1 in {0.162 (computed), 1e-3 (what-if)}.

**Baselines:** dark 13C (8.2 ms) and illuminated 13C (Maurer 2012, F = 0.87 at 1 s).

Output: docs/phase2/data/candidates_ab_grid.json.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

from alphaqchip.qec.nv_rt_register import (
    PHASE_FLIP,
    NVRTParams,
    Readout,
    baseline_dark,
    baseline_illuminated,
    evaluate,
    ideal_register,
    init_populations,
)
from alphaqchip.spin import nv_relaxation

OUT = Path("docs/phase2/data")
SHOTS = {"train_shots": 150_000, "test_shots": 75_000}
SEED = 20261013


def run(prm: NVRTParams, baseline: Any) -> dict[str, Any]:
    r = evaluate(PHASE_FLIP, prm, rounds=(1, 2, 3), seed=SEED, **SHOTS)
    t = r["round_time_s"]
    out = {k: r[k] for k in ("round_time_s", "eps_prep", "eps_round", "eps_round_upper",
                             "saturated")}
    out.update({"label": prm.label, "baseline_same_time": baseline(t),
                "baseline_dark_13C": baseline_dark(t),
                "break_even": (not r["saturated"]) and r["eps_round_upper"] < baseline(t)})
    print(f"{prm.label:70s} t {t * 1e3:8.3f} ms eps {r['eps_round']:.4f} base "
          f"{out['baseline_same_time']:.4f} sat {r['saturated']}", flush=True)
    return out


def pl6_proxy() -> list[dict[str, Any]]:
    rows = []

    def pl6_base(t: float) -> float:
        import math
        return 0.5 * (1.0 - math.exp(-t / 244e-6))

    for a, al in ((10e6, "strong 10 MHz"), (50e3, "weak 50 kHz")):
        for reps in (1, 30, 300):
            ro = Readout(f"whatif_{reps}x6us", 0.01, reps, 6e-6, 1e-6, "what-if")
            prm = NVRTParams(ideal_register(3, a), ro, t1=149e-6, gamma_over_omega=1.0,
                             p_plus=0.0, p_minus=0.0, t2_dd=2 * 149e-6, t_map=0.0,
                             readout_backaction=True,
                             label=f"PL6 {al}, {reps} reps, NV back-action proxy")
            rows.append(run(prm, pl6_base))
    return rows


def nv_grid() -> list[dict[str, Any]]:
    _, pm, pp = init_populations()
    t1 = nv_relaxation.t1(300.0)
    rows = []
    for reps, err, coll in ((200, 0.03, "100x"), (2000, 0.02, "10x"), (20000, 0.01, "1x")):
        ro = Readout(f"{reps}x6us_{err}", err, reps, 6e-6, 1e-6,
                     f"what-if: {coll} Dreau photon collection")
        for a in (5e3, 10e3, 20e3, 50e3):
            for p_leak, pl in ((pp, "p+1 computed"), (1e-3, "p+1 1e-3")):
                prm = NVRTParams(ideal_register(3, a), ro, t1=t1, gamma_over_omega=2.0,
                                 p_plus=p_leak, p_minus=p_leak if p_leak < 0.01 else pm,
                                 label=f"NV 300K A={a / 1e3:g}kHz reps={reps} ({coll}) {pl}")
                rows.append(run(prm, baseline_illuminated))
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out = {"pl6_backaction_proxy": pl6_proxy(), "nv_grid": nv_grid(), "shots": SHOTS,
           "seed": SEED}
    out["runtime_s"] = time.time() - t0
    (OUT / "candidates_ab_grid.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
