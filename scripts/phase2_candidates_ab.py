"""Phase II, candidates A and B: room-temperature electron-nuclear QEC registers (SiC PL6 and NV)
through the same validated machinery (PR #12, alphaqchip.qec.nv_rt_register).

**What is identical across platforms.**
- The code: the phase-flip-3 memory (one electron ancilla, three nuclear data), plus the
  [[5,1,3]] code for the NV.
- The register designs: ideal selective CROTs at the first DD resonance, so gate time
  ~ (pi/4) / A_perp, for weak (20-200 kHz) or strong (10 MHz) coupling.
- The noise mechanisms: electron T1 jumps into +1 during the dark part (a correlated burst on
  all data), initialisation leakage, readout error, readout back-action. The NV's optical-cycle
  back-action is used for the NV; PL6's photophysics is unknown, so its back-action is zero
  (optimistic, as in PR #12).

**What differs: measured parameters only.**
- **PL6:** T1 = 149 us (Li 2022) and r = gamma/Omega in {0, 1} (unknown). There is no room-
  temperature single-shot readout, so every PL6 readout is a labelled what-if: 6 us x {1, 300}
  repetitions at 1 % error. The physical baseline is the best demonstrated PL6 memory, the
  stored nuclear Bell state (244 us).
- **NV:** T1 from the Cambria 2023 fit (6 ms at 300 K, 20 ms at 250 K) and gamma/Omega = 2. The
  realistic readout is Dréau 2013 (96 % in 120 ms); the what-if readouts take 1-20 ms at 99 %.
  The baselines are the dark 13C (8.2 ms) and the illuminated 13C (Maurer 2012, F = 0.87 at
  1 s).

**NV alternatives** (challenging the PR #12 star-register design):
- coupling strength (gate speed against back-action);
- spin-1 decoupling of +1 sojourns (what-if: plus_one_dephasing = False);
- better initialisation (p+1 = 1e-3);
- a faster readout;
- the code.

Then a T1 scan for the requirement: the T1 at which the logical error per round falls below
the physical baseline over the same elapsed time (break-even).

Output: docs/phase2/data/candidates_ab.json.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

from alphaqchip.qec.nv_rt_register import (
    PHASE_FLIP,
    READOUT_DREAU,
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
SHOTS = {"train_shots": 200_000, "test_shots": 100_000}
SEED = 20261012


def pl6_baseline(t: float) -> float:
    """Best demonstrated room-temperature PL6 memory: stored nuclear Bell, 244 us (Ren 2026)."""
    return 0.5 * (1.0 - math.exp(-t / 244e-6))


def run(code: Any, prm: NVRTParams, baseline: Any) -> dict[str, Any]:
    r = evaluate(code, prm, rounds=(1, 2, 3), seed=SEED, **SHOTS)
    t = r["round_time_s"]
    keep = {k: r[k] for k in ("code", "round_time_s", "eps_prep", "eps_round", "eps_round_upper",
                              "saturated")}
    keep["label"] = prm.label
    keep["baseline_same_time"] = baseline(t)
    keep["break_even"] = (not r["saturated"]) and r["eps_round_upper"] < baseline(t)
    keep["margin"] = (baseline(t) / r["eps_round"]) if r["eps_round"] > 0 else math.inf
    print(f"{prm.label:48s} t_round {t * 1e3:8.3f} ms eps_round {r['eps_round']:.4f} "
          f"(<= {r['eps_round_upper']:.4f}) baseline {keep['baseline_same_time']:.4f} "
          f"sat {r['saturated']}", flush=True)
    return keep


def pl6_cases() -> list[dict[str, Any]]:
    out = []
    for a, alabel in ((10e6, "strong 10 MHz (29Si-like)"), (50e3, "weak 50 kHz")):
        for r_dq in (0.0, 1.0):
            for reps in (1, 300):
                ro = Readout(f"whatif_{reps}x6us", 0.01, reps, 6e-6, 1e-6,
                             "what-if: no room-temperature single-shot PL6 readout exists")
                prm = NVRTParams(ideal_register(3, a), ro, t1=149e-6, gamma_over_omega=r_dq,
                                 p_plus=0.0, p_minus=0.0, t2_dd=2 * 149e-6, t_map=0.0,
                                 readout_backaction=False,
                                 label=f"PL6 {alabel}, r={r_dq:g}, readout {reps}x6us")
                out.append(run(PHASE_FLIP, prm, pl6_baseline))
    return out


def nv_cases() -> list[dict[str, Any]]:
    _p0, pm, pp = init_populations()
    t1_300 = nv_relaxation.t1(300.0)
    base = NVRTParams(ideal_register(3, 50e3), READOUT_DREAU, t1=t1_300, gamma_over_omega=2.0,
                      p_plus=pp, p_minus=pm, label="NV PR12-like: 50 kHz, Dreau readout")
    fast = Readout("whatif_5ms_99", 0.01, 800, 6e-6, 1e-6, "what-if: 99 % in ~5 ms")
    cases = [
        ("NV PR12-like: 50 kHz, Dreau readout (realistic)", base),
        ("NV 20 kHz, Dreau readout", replace(base, register=ideal_register(3, 20e3))),
        ("NV 200 kHz, Dreau readout", replace(base, register=ideal_register(3, 200e3))),
        ("NV 50 kHz, readout 99 % in 5 ms (what-if)", replace(base, readout=fast)),
        ("NV 50 kHz, 5 ms readout, p+1 = 1e-3 (what-if)",
         replace(base, readout=fast, p_plus=1e-3, p_minus=1e-3)),
        ("NV 50 kHz, 5 ms, p+1 1e-3, spin-1 decoupling (what-ifs)",
         replace(base, readout=fast, p_plus=1e-3, p_minus=1e-3, plus_one_dephasing=False)),
        ("NV 250 K: 50 kHz, 5 ms readout, p+1 1e-3 (what-ifs)",
         replace(base, readout=fast, p_plus=1e-3, p_minus=1e-3, t1=nv_relaxation.t1(250.0),
                 gamma_over_omega=nv_relaxation.gamma(250.0) / nv_relaxation.omega(250.0))),
    ]
    out = []
    for label, prm in cases:
        prm = replace(prm, label=label)
        out.append(run(PHASE_FLIP, prm, baseline_illuminated))
        out[-1]["baseline_dark_13C"] = baseline_dark(out[-1]["round_time_s"])
    return out


def t1_requirement() -> list[dict[str, Any]]:
    """T1 scan with the most favourable demonstrated-mechanism design (50 kHz, 5 ms readout at
    99 %, p+1 = 1e-3): where does the round error drop below the illuminated 13C baseline?"""
    fast = Readout("whatif_5ms_99", 0.01, 800, 6e-6, 1e-6, "what-if: 99 % in ~5 ms")
    out = []
    for t1 in (6e-3, 30e-3, 180e-3, 1.0):
        prm = NVRTParams(ideal_register(3, 50e3), fast, t1=t1, gamma_over_omega=2.0,
                         p_plus=1e-3, p_minus=1e-3, label=f"NV T1 = {t1 * 1e3:g} ms (scan)")
        out.append(run(PHASE_FLIP, prm, baseline_illuminated))
    for t1 in (0.149e-3, 1e-3, 6e-3, 30e-3):
        ro = Readout("whatif_1x6us", 0.01, 1, 6e-6, 1e-6, "what-if: single 6 us shot at 99 %")
        prm = NVRTParams(ideal_register(3, 10e6), ro, t1=t1, gamma_over_omega=1.0, p_plus=0.0,
                         p_minus=0.0, t2_dd=2 * t1, t_map=0.0, readout_backaction=False,
                         label=f"PL6-like strong, 6 us readout, T1 = {t1 * 1e3:g} ms (scan)")
        out.append(run(PHASE_FLIP, prm, pl6_baseline))
    return out


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out = {"pl6": pl6_cases(), "nv": nv_cases(), "t1_scan": t1_requirement(),
           "nv_t1_model": {str(t): nv_relaxation.t1(t) for t in (300.0, 250.0, 200.0, 137.0)},
           "shots": SHOTS, "seed": SEED}
    out["runtime_s"] = time.time() - t0
    (OUT / "candidates_ab.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
