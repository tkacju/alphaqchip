"""Experimental Gate 0, WS4: what the ensemble transfer data say about the island's swap, and
what the island needs.

**Part A. Brown 2011's two-way transfer, decomposed** (arXiv:1011.5157v2; numbers verified
from the full text, docs/experimental_gate0/fullerene_gate.md section 1).
- Six input-state fidelities (Suppl. Fig. 8) give the average fidelity and, by
  F_pro = (3 F_avg - 1) / 2 (qubit), the process fidelity. This is compared with the
  reported chi_II = 0.88.
- Transverse states (+-X, +-Y) give the two-way coherence factor c = 2 F - 1. Z states give
  the population error.
- **The electron-decoherence floor.** During each 10 us rf pi the qubit sits in an
  electron(-nuclear) coherence that the Hahn reference does not include. Over two transfers
  this gives c_T2 = exp(-2 t_rf / T2e), with T2e between the 10 K Hahn value (160 us) and
  the instantaneous-diffusion-free extrapolation (300 us).
- **BB1** (Suppl. Fig. 10) moves the +X state from 0.898 to 0.937. That is the
  microwave-pulse share; the rest is the rf pulses and other systematics.

**Part B. Scaling to the island's single-molecule swap** (14N, 0.05-0.15 T, RF B1 6 mT):
error = t_swap / (2 T2e) + pulse error, over the island's assumption (T2e = T2_dd of the
deuterated derivative, 2.09 ms [H1]) and Brown-like coherence.

**Part C. The island's requirement** under the corrected models: the Phase IV periodic
sampler (Protocol A, design b, repair every 2 rounds) over swap error x T2n. It reports
Lambda 5->7 and eps_L(7) against the matched one-nitrogen memory.

Output: docs/experimental_gate0/data/fullerene_gate.json.
Usage: PYTHONPATH=src python scripts/gate0_fullerene_gate.py [--quick] [--workers 7]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

OUT = Path("docs/experimental_gate0/data")

# Brown et al., PRL 106, 110504 (2011), arXiv:1011.5157v2 (verified 2026-10-13)
BROWN = {
    "state_fidelity_two_way": {"+X": 0.898, "+Y": 0.893, "+Z": 0.956, "-X": 0.895,
                               "-Y": 0.899, "-Z": 0.940, "identity (mixed)": 0.998},
    "process_fidelity_chi_II": 0.88,
    "bb1_plusX_state_fidelity": 0.937,
    "t_rf_pi_s": 10e-6,
    "t_mw_pi_s": 80e-9,
    "t2e_hahn_10K_s": 160e-6,
    "t2e_extrapolated_s": 300e-6,
    "t2n_10K_s": 0.135,
}
SWAPS = (1.2e-3, 4e-3, 1e-2, 3e-2)
T2NS = (0.017, 0.1, 0.135)


def part_a() -> dict[str, Any]:
    f = BROWN["state_fidelity_two_way"]
    axial = [f[k] for k in ("+X", "+Y", "+Z", "-X", "-Y", "-Z")]
    f_avg = sum(axial) / 6  # the six axial states are a 2-design for a qubit
    f_pro = (3 * f_avg - 1) / 2
    c_eff = 2 * sum(f[k] for k in ("+X", "+Y", "-X", "-Y")) / 4 - 1
    pop_err = 1 - (f["+Z"] + f["-Z"]) / 2
    floors = {}
    for label, t2e in (("hahn_160us", BROWN["t2e_hahn_10K_s"]),
                       ("extrapolated_300us", BROWN["t2e_extrapolated_s"])):
        c_t2 = math.exp(-2 * BROWN["t_rf_pi_s"] / t2e)
        floors[label] = {
            "c_T2_two_way": c_t2,
            "share_of_coherence_loss": (1 - c_t2) / (1 - c_eff),
            "one_way_process_infidelity_floor": (1 - math.sqrt(c_t2)) / 2,
        }
    c_bb1 = 2 * BROWN["bb1_plusX_state_fidelity"] - 1
    c_plain_x = 2 * f["+X"] - 1
    return {
        "inputs": BROWN,
        "average_fidelity_six_states": f_avg,
        "process_fidelity_from_states": f_pro,
        "process_fidelity_reported": BROWN["process_fidelity_chi_II"],
        "coherence_factor_two_way": c_eff,
        "population_error_two_way": pop_err,
        "one_way_process_infidelity_if_split_equally": (1 - math.sqrt(f_pro)),
        "electron_decoherence_floor": floors,
        "bb1": {"c_plusX_plain": c_plain_x, "c_plusX_bb1": c_bb1,
                "mw_pulse_share_of_plusX_coherence_loss": (c_bb1 - c_plain_x) / (1 - c_plain_x),
                "remaining_after_bb1_two_way": 1 - c_bb1},
        "reading": "Electron decoherence during the two 10 us rf pulses explains 30-57 % of the "
                   "transverse loss; BB1 microwave pulses remove ~38 % of the +X loss; the rest "
                   "is rf-pulse error and other systematics. With perfect pulses the same "
                   "sequence keeps a one-way floor of 1.6-3.0 % from T2e alone.",
    }


def part_b() -> dict[str, Any]:
    t2_dd = 2.09e-3  # the island's H1 assumption (CCE, deuterated derivative, DD)
    t_swap = 2 * t2_dd * 1.2e-3  # the swap duration implied by 1.2e-3 = t / (2 T2)
    rows = []
    for label, t2e in (("island H1 (T2_dd 2.09 ms, deuterated, assumed)", t2_dd),
                       ("Brown pristine, extrapolated 300 us", 300e-6),
                       ("Brown pristine, Hahn 160 us at 10 K", 160e-6)):
        floor = t_swap / (2 * t2e)
        for eps in (0.0, 1e-4, 1e-3, 1e-2, 3e-2):
            rows.append({"coherence": label, "t2e_s": t2e, "pulse_error": eps,
                         "swap_error": floor + eps})
    return {"t_swap_implied_s": t_swap, "rows": rows,
            "reading": "1.2e-3 holds only with T2e >= ~2 ms under the swap (7-13x the pristine "
                       "ensemble value) and pulse errors <= ~1e-4; with Brown-like coherence "
                       "the floor alone is 0.8-1.6 %."}


def scan_point(args: tuple[float, float, bool, int]) -> dict[str, Any]:
    swap, t2n, quick, seed = args
    from phase2_candidate_c import Island
    from phase4_island_repair import inputs, run_periodic, t_pass

    from alphaqchip.phase4.island_sampler import RepairSchedule, RepairSpec

    inp = inputs()
    isl = replace(Island(), swap=swap, t2n=t2n)
    eps_mol = inp["mol_reset_ref_to_flagged"] + 0.0049 * (1 - inp["mol_reset_flagged_to_ref"])
    data = RepairSpec(inp["table_mol"], eps_flagged=eps_mol, eps_other=3e-4, depol=0.0,
                      z_extra=inp["t_win_b"] / (2 * t2n), spectator=inp["spect_mol"],
                      repaired_random=True)
    anc = RepairSpec(inp["table_nv"], eps_flagged=inp["nv_res_flagged"],
                     eps_other=inp["nv_res_other"], depol=0.0, spectator=inp["spect_nv"],
                     repaired_random=False)
    tp = t_pass(inp, "A", "b")
    sched = RepairSchedule(every=2, t_pass=tp, t2n=t2n, burn_rounds=30, data=data, ancilla=anc)
    shots = {5: 10_000, 7: 6_000} if quick else {5: 40_000, 7: 24_000}
    t0 = time.time()
    r = run_periodic(sched, (5, 7), seed, shots, isl=isl)
    mean_round = r["mean_round_us"] * 1e-6
    matched = mean_round * (1 / (2 * t2n) + 1 / (2 * isl.t_exit_storage))
    lam = r["Lambda"]["5->7"]
    return {"swap": swap, "t2n_s": t2n, "Lambda_5_7": lam, "per_round": r["per_round"],
            "errors": r["errors"], "matched_memory_per_round": matched,
            "eps7_over_matched": r["per_round"][7] / matched, "mean_round_us": r["mean_round_us"],
            "runtime_s": time.time() - t0}


def part_c(quick: bool, workers: int) -> list[dict[str, Any]]:
    jobs = [(s, t, quick, 20261013 + 17 * i) for i, (s, t) in
            enumerate((s, t) for s in SWAPS for t in T2NS)]
    with ProcessPoolExecutor(workers) as ex:
        rows = list(ex.map(scan_point, jobs))
    for r in rows:
        print(f"swap {r['swap']:.1e} T2n {r['t2n_s']:.3f}: Lambda {r['Lambda_5_7']['Lambda']:.2f} "
              f"[{r['Lambda_5_7']['lo']:.2f}, {r['Lambda_5_7']['hi']:.2f}], eps7/matched "
              f"{r['eps7_over_matched']:.2f}", flush=True)
    return rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--workers", type=int, default=7)
    args = ap.parse_args()
    t0 = time.time()
    out: dict[str, Any] = {"A_brown_decomposition": part_a(), "B_island_swap_scaling": part_b()}
    print(json.dumps({k: v for k, v in out["A_brown_decomposition"].items() if k != "inputs"},
                     indent=1, default=float)[:1800], flush=True)
    out["C_requirement_scan"] = part_c(args.quick, args.workers)
    out["runtime_s"] = time.time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    name = "fullerene_gate_quick.json" if args.quick else "fullerene_gate.json"
    (OUT / name).write_text(json.dumps(out, indent=1, default=float))
    print("wrote", OUT / name, f"{out['runtime_s']:.0f} s")


if __name__ == "__main__":
    main()
