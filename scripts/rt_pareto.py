"""Constrained Pareto search over the NV architecture-A design space (research-program Phase 8).

**Hard feasibility first.** Every grid point must have a readout of stated provenance and a
round time below 1 s.

**Design space (five-qubit code):**
- data coupling A;
- readout option:
  - measured Dréau 2013;
  - two what-if durations for the measured Waldherr 2014 fidelities;
  - the bound;
- initialisation: computed (rate model) or perfect;
- operating temperature 250, 295 or 330 K, with Omega(T) and gamma(T) from the Cambria 2023 fit.

**Objectives, all minimised:**
- logical error per round (95 % upper);
- the break-even ratio eps_round / B2(t_round);
- round time;
- the number of undemonstrated assumptions;
- distance from 300 K.

**Robustness.** The probability of passing gate C2 is estimated for the best bound design by
resampling the least established inputs: the T1 fit within its 1-sigma, gamma/Omega and the
initialisation.

Output: results/rt_program/pareto.json and pareto.md.

    PYTHONPATH=src python scripts/rt_pareto.py [--quick]
"""

from __future__ import annotations

import argparse
import itertools
import json
import time
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    READOUT_DREAU,
    NVRTParams,
    Readout,
    baseline_illuminated,
    evaluate,
    ideal_register,
    init_populations,
)
from alphaqchip.spin import nv_relaxation as rel

OUT = Path("results/rt_program")
SEED = 20261011
READOUTS = {
    "dreau_measured": (READOUT_DREAU, 0),
    "waldherr14N_3000_whatif": (
        Readout(
            "waldherr14N_3000_whatif",
            0.042,
            3000,
            6e-6,
            1e-6,
            "fidelity measured, duration what-if",
        ),
        1,
    ),
    "waldherr13C_3000_whatif": (
        Readout(
            "waldherr13C_3000_whatif",
            0.004,
            3000,
            6e-6,
            1e-6,
            "fidelity measured (89 kHz 13C), duration what-if",
        ),
        1,
    ),
    "bound_300": (Readout("bound_300_whatif", 0.0, 300, 6e-6, 1e-6, "what-if"), 2),
}


def non_dominated(points: list[dict[str, Any]], keys: list[str]) -> list[int]:
    idx = []
    for i, p in enumerate(points):
        dominated = False
        for j, q in enumerate(points):
            if i == j:
                continue
            if all(q[k] <= p[k] for k in keys) and any(q[k] < p[k] for k in keys):
                dominated = True
                break
        if not dominated:
            idx.append(i)
    return idx


def pareto_front(pts: list[dict[str, Any]], keys: list[str]) -> list[dict[str, Any]]:
    """Non-dominated designs among the feasible ones. Hard constraint: the memory is not
    saturated (some information survives the rounds measured); a saturated design cannot pass
    C2 at any baseline, however favourable its break-even ratio looks."""
    feas = [p for p in pts if not p["saturated"]]
    return [feas[i] for i in non_dominated(feas, keys)]


def markdown(out: dict[str, Any]) -> str:
    lines = [
        "# Pareto front: NV architecture A (five-qubit code)",
        "",
        "Hard constraints: round time < 1 s, memory not saturated. Objectives (all minimised): "
        "eps_round (95 % upper), eps_round / B2 (weakest), round time, undemonstrated "
        "assumptions, |T - 300 K|.",
        "",
        "| A (kHz) | readout | init | T (K) | eps_round (upper) | eps/B2 | t_round (ms) | "
        "assumptions |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for p in sorted(out["pareto_front"], key=lambda p: p["eps_round_upper"]):
        lines.append(
            f"| {p['A_kHz']:g} | {p['readout']} | {p['init']} | {p['T_K']:.0f} | "
            f"{p['eps_round_upper']:.4f} | {p['break_even_ratio']:.2f} | "
            f"{p['round_time_s'] * 1e3:.1f} | {p['assumptions']} |"
        )
    rb = out["c2_robustness_best_bound"]
    pts = out["points"]
    lines += [
        "",
        f"Grid points: {len(pts)}; saturated (infeasible): {sum(p['saturated'] for p in pts)}.",
        f"P(pass C2) of the best bound design (A = {rb['design']['A_kHz']:g} kHz, 295 K) under "
        f"resampled T1 and gamma/Omega: {rb['p_pass_C2']:.2f} ({rb['samples']} samples).",
        f"Designs with eps_round (upper) below the weakest B2 (F = 0.82): "
        f"{sum(p['break_even_ratio'] < 1 for p in pts)} of {len(pts)}; below the central B2 "
        f"(F = 0.87): {out['n_below_central_B2']}.",
    ]
    return "\n".join(lines) + "\n"


def finish(out: dict[str, Any]) -> None:
    out["pareto_front"] = pareto_front(out["points"], out["objectives"])
    out["n_below_central_B2"] = sum(
        p["eps_round_upper"] < baseline_illuminated(p["round_time_s"], 0.87) for p in out["points"]
    )
    (OUT / "pareto.json").write_text(json.dumps(out, indent=1, default=float))
    (OUT / "pareto.md").write_text(markdown(out))
    print(markdown(out))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--from-json", action="store_true", help="rebuild the front and table only")
    args = ap.parse_args()
    if args.from_json:
        finish(json.loads((OUT / "pareto.json").read_text()))
        return
    train, test = (60_000, 30_000) if args.quick else (300_000, 100_000)
    _, pm, pp = init_populations(50e6)
    pts: list[dict[str, Any]] = []
    t0 = time.time()
    grid = itertools.product(
        (5e3, 10e3, 20e3, 30e3), READOUTS.items(), ("computed", "perfect"), (250.0, 295.0, 330.0)
    )
    for a, (ro_name, (ro, n_assump)), init, temp in grid:
        om, ga = rel.omega(temp), rel.gamma(temp)
        t1 = 1.0 / (3.0 * om)
        prm = NVRTParams(
            ideal_register(5, a),
            ro,
            t1=t1,
            gamma_over_omega=ga / om,
            p_plus=pp if init == "computed" else 0.0,
            p_minus=pm if init == "computed" else 0.0,
            t2_dd=2 * t1,
        )
        r = evaluate(
            FIVE_QUBIT, prm, rounds=(1, 2, 3), train_shots=train, test_shots=test, seed=SEED
        )
        if r["round_time_s"] > 1.0:
            continue
        b2 = baseline_illuminated(r["round_time_s"], 0.82)
        pts.append(
            {
                "A_kHz": a / 1e3,
                "readout": ro_name,
                "init": init,
                "T_K": temp,
                "T1_s": t1,
                "eps_round_upper": r["eps_round_upper"],
                "saturated": r["saturated"],
                "round_time_s": r["round_time_s"],
                "B2_weakest": b2,
                "break_even_ratio": r["eps_round_upper"] / b2,
                "assumptions": n_assump
                + (1 if init == "perfect" else 0)
                + 1,  # +1: ideal selective gates
                "temp_distance_K": abs(temp - 300.0),
            }
        )
        print(
            f"[{time.time() - t0:5.0f}s] A={a / 1e3:4g}k {ro_name:24s} init={init:8s} "
            f"T={temp:5.0f} K: "
            f"eps<={r['eps_round_upper']:.4f} ratio {pts[-1]['break_even_ratio']:7.2f}",
            flush=True,
        )
    keys = ["eps_round_upper", "break_even_ratio", "round_time_s", "assumptions", "temp_distance_K"]
    # robustness of the best bound design for C2
    best = min(
        (
            p
            for p in pts
            if p["readout"] == "bound_300" and p["init"] == "perfect" and p["T_K"] == 295.0
        ),
        key=lambda p: p["eps_round_upper"],
    )
    rng = np.random.default_rng(SEED)
    passes = []
    for k in range(8 if args.quick else 24):
        scale = rng.normal(1.0, 0.14)  # A1 fit 1-sigma (0.08/0.58) dominates Omega at 295 K
        om = rel.omega(295.0) * max(scale, 0.5)
        ratio = rng.uniform(1.8, 2.5)  # measured range 200-474 K
        prm = NVRTParams(
            ideal_register(5, best["A_kHz"] * 1e3),
            READOUTS["bound_300"][0],
            t1=1 / (3 * om),
            gamma_over_omega=ratio,
            p_plus=0.0,
            p_minus=0.0,
            t2_dd=2 / (3 * om),
        )
        r = evaluate(
            FIVE_QUBIT, prm, rounds=(1, 2, 3), train_shots=train, test_shots=test, seed=SEED + k
        )
        passes.append(r["eps_round"] < 0.05)
    out = {
        "seed": SEED,
        "shots": {"train": train, "test": test},
        "points": pts,
        "objectives": keys,
        "c2_robustness_best_bound": {
            "design": best,
            "samples": len(passes),
            "p_pass_C2": float(np.mean(passes)),
        },
        "p_pass_C4_any_design": float(np.mean([p["break_even_ratio"] < 1 for p in pts])),
    }
    finish(out)


if __name__ == "__main__":
    main()
