"""Discriminating tests requested by the three adversarial reviews (research-program Phase 9).

Each test changes one modelling choice of the NV architecture-A slice and reruns the five-qubit
memory. The base design is the best bound design (A = 20 kHz).

**Physics:**
- P1: readout back-action calibrated to Unden 2016 (variance x 10.7);
- P2: a spin-1 decoupling that cancels the mS = +1 dephasing (what-if), with perfect and with
  computed initialisation;
- P3: T2 under DD equal to the measured natural-abundance Hahn T2 (0.65 ms), not 2 T1;
- P4: the CROT time at 0.62 T from exact propagators (T A_perp = 1.28), not pi/4.

**QEC:**
- Q1: four times the decoder training data;
- Q2: five rounds instead of three for the per-round fit.

**Experimental:**
- E1: the NV in NV0 during the dark period (steady-state NV- population 0.753, measured);
- E2: register yield over 30 natural-abundance lattice samples;
- E3: the measured 20 ms readout (83 %, Dréau 2013) instead of the what-if 300 repetitions.

Output: results/rt_program/reviews.json.

    PYTHONPATH=src python scripts/rt_reviews.py
"""

from __future__ import annotations

import json
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

from alphaqchip.evidence import load_evidence
from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    NVRTParams,
    Readout,
    baseline_illuminated,
    evaluate,
    ideal_register,
    init_populations,
)
from alphaqchip.spin.nv_dd_gates import lattice_register

OUT = Path("results/rt_program")
SEED = 20261011
A_BEST = 20e3
BOUND_RO = Readout("bound_300_whatif", 0.0, 300, 6e-6, 1e-6, "what-if")


def base(**kw: Any) -> NVRTParams:
    reg = kw.pop("register", ideal_register(5, A_BEST))
    return NVRTParams(reg, kw.pop("readout", BOUND_RO), **{"p_plus": 0.0, "p_minus": 0.0, **kw})


def ev(
    prm: NVRTParams, train: int = 1_000_000, test: int = 200_000, rounds=(1, 2, 3)
) -> dict[str, Any]:
    r = evaluate(FIVE_QUBIT, prm, rounds=rounds, train_shots=train, test_shots=test, seed=SEED)
    unseen = max(p["unseen_fraction"] for b in FIVE_QUBIT.logicals for p in r[b]["points"])
    return {
        "eps_round": r["eps_round"],
        "eps_round_upper": r["eps_round_upper"],
        "saturated": r["saturated"],
        "eps_prep": r["eps_prep"],
        "round_time_s": r["round_time_s"],
        "B2_weakest": baseline_illuminated(r["round_time_s"], 0.82),
        "max_unseen_fraction": unseen,
    }


def main() -> None:
    t0 = time.time()
    db = load_evidence()
    _, pm, pp = init_populations(50e6)
    out: dict[str, Any] = {
        "seed": SEED,
        "base": "five-qubit, ideal register A = 20 kHz, bound readout, perfect init",
    }

    def log(k: str, v: dict[str, Any]) -> None:
        out[k] = v
        print(
            f"[{time.time() - t0:5.0f}s] {k:45s} eps_round {v['eps_round']:.4f}"
            f"{' SAT' if v['saturated'] else ''} B2 {v['B2_weakest']:.4f} "
            f"unseen {v['max_unseen_fraction']:.3f}",
            flush=True,
        )

    log("base", ev(base()))
    # physics
    for a in (5e3, 10e3, 20e3):
        log(
            f"P1_backaction_x10.7_A{a / 1e3:g}kHz",
            ev(base(register=ideal_register(5, a), backaction_scale=10.7)),
        )
    log("P2_no_plus_one_dephasing_perfect_init", ev(base(plus_one_dephasing=False)))
    log(
        "P2_no_plus_one_dephasing_computed_init",
        ev(base(plus_one_dephasing=False, p_plus=pp, p_minus=pm)),
    )
    t2_hahn = db.parameter("nv.T2_hahn.rt.natural", "ms") * 1e-3
    log("P3_t2dd_equals_natural_hahn", ev(base(t2_dd=t2_hahn)))
    reg = ideal_register(5, A_BEST)
    slow = replace(
        reg, gate_time=tuple(1.28 / A_BEST for _ in range(5)), label="ideal_1.28_over_Aperp"
    )
    log("P4_crot_time_1.28_over_Aperp", ev(base(register=slow)))
    # QEC
    log("Q1_training_x4", ev(base(), train=4_000_000))
    log("Q2_five_rounds", ev(base(), rounds=(1, 2, 3, 4, 5)))
    # experimental
    nv_minus = db.parameter("nv.charge.nv_minus.steady")
    log("E1_nv0_in_dark_period", ev(base(p_plus=1.0 - nv_minus)))
    yields = []
    for s in range(1, 31):
        r = lattice_register(s)
        ok = r["ok"] and all(
            g["target_error"] + sum(g["spectator_error"]) <= 1e-2 for g in r["gates"]
        )
        yields.append(bool(ok))
    out["E2_register_yield"] = {
        "samples": len(yields),
        "fraction_with_5_gates_below_1e-2": sum(yields) / len(yields),
        "criteria": "natural abundance, |A_par| 2-40 kHz, A_perp > 2 kHz, r > 0.7 nm, "
        "DD order <= 9, 0.1 ns timing, 0.62 T",
    }
    print(f"E2 register yield {sum(yields)}/{len(yields)}", flush=True)
    log(
        "E3_dreau_20ms_83pct_readout",
        ev(base(readout=Readout("dreau_2013_3000", 0.17, 3000, 6.67e-6, 1e-6, "measured"))),
    )
    out["runtime_s"] = time.time() - t0
    (OUT / "reviews.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
