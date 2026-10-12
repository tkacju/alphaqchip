"""Phase II Task 5: the eight QEC metrics, reported separately for every candidate.

The definitions are in alphaqchip.phase2.metrics and are never conflated. In particular, the
suppression ratio Lambda_d = eps_L(d) / eps_L(d + 2) is not the threshold scale p_th / p_eff.

**Candidate C (5 K N@C60 island)** uses the refined runs in candidate_c.json
(`refined_100k_64k_shots`). Added here:
- the baseline at d = 3 and d = 9, to test the predicted scaling outside the fitted pair;
- ablations for metric 6: no leakage (no CZ leakage, hence nothing to seep) and no
  correlated ZZ;
- the Pauli-twirl correction from the trajectory cross-check. Full-manifold trajectories gave
  1.9-2.5x the twirled error when quasi-static detuning dominates
  (trajectory_crosscheck.json). Here the quasi-static gate term is scaled by 2.5.

**The matched physical memory** is one 15N storing |+> (the same basis as the X-memory
experiment), with its electron shelved in |3/2>, over one round. It is built from the code
model's own channel: p = t / (2 T2n) + t / (2 t_exit). T2n is hypothesis H2, so a win
against it is model-internal break-even, not genuine break-even against a demonstrated
memory.

**Candidates A and B (300 K)** come from archsearch.json and candidates_ab*.json. They have
single-distance codes, so Lambda and the scaling prediction are undefined. A distance family
would need inter-register links, which no design here specifies physically (filter F4).

Output: docs/phase2/data/qec_metrics.json.
"""

from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))

from phase2_candidate_c import Island, decisive_cases

from alphaqchip.phase2.leakage import leaky_memory
from alphaqchip.phase2.metrics import (
    per_round,
    ratio_ci,
    report,
    scaling_fit,
    wilson,
)

DATA = Path("docs/phase2/data")
SEED = 20261015
SHOTS = {3: 150_000, 5: 100_000, 7: 64_000, 9: 32_000}


def matched_physical(isl: Island) -> float:
    """One stored 15N in |+>, electron shelved, over one round (the code model's channel)."""
    t = isl.round_time()
    return t / (2 * isl.t2n) + t / (2 * isl.t_exit_storage)


def run(isl: Island, ds: tuple[int, ...], seed: int) -> dict[int, dict[str, Any]]:
    n, lk = isl.channels()
    out = {}
    for d in ds:
        t0 = time.time()
        r = leaky_memory(n, lk, d, d, SHOTS[d], seed=seed + d)
        r["runtime_s"] = time.time() - t0
        out[d] = r
        print(f"  d={d}: {r['errors']}/{r['shots']} -> {r['per_round']:.3e} per round "
              f"({r['runtime_s']:.0f} s)", flush=True)
    return out


def counts(runs: dict[int, dict[str, Any]]) -> dict[int, tuple[int, int, int]]:
    return {d: (r["errors"], r["shots"], r["rounds"]) for d, r in runs.items()}


def candidate_c(cc: dict[str, Any]) -> dict[str, Any]:
    base = Island()
    out: dict[str, Any] = {
        "island_params": asdict(base),
        "break_even_status": "model-internal: the matched physical memory (one 15N, electron "
                             "shelved) uses the same unmeasured T2n (H2) and storage channel as "
                             "the code; genuine break-even needs a measured single-molecule "
                             "memory",
    }
    refined = cc["refined_100k_64k_shots"]
    cases = decisive_cases(base)
    # the refined (5, 7) pairs: metrics from the stored counts
    reports = {}
    for name, isl in cases.items():
        r = refined[name]
        cnt = {5: (r["errors5"], 100_000, 5), 7: (r["errors7"], 64_000, 7)}
        eps = {5: r["p5"], 7: r["p7"]}
        reports[name] = report(eps, isl.round_time(), matched_physical(isl), counts=cnt,
                               leak_fraction=r["stationary_leak"])
    out["refined_pairs"] = reports
    # the baseline across d = 3..9 (fresh, independent seeds)
    print("baseline d = 3, 5, 7, 9", flush=True)
    full = run(base, (3, 5, 7, 9), SEED)
    eps_full = {d: r["per_round"] for d, r in full.items()}
    fit_57 = scaling_fit({d: eps_full[d] for d in (5, 7)})
    pred_9 = fit_57["C"] * fit_57["Lambda_fit"] ** (-5) if fit_57 else math.nan
    lo9, hi9 = wilson(full[9]["errors"], full[9]["shots"])
    out["baseline_d3_to_d9"] = {
        "runs": {d: dict(r) for d, r in full.items()},
        "report": report(eps_full, base.round_time(), matched_physical(base),
                         counts=counts(full), leak_fraction=full[5]["stationary_leaked_fraction"]),
        "scaling_test": {
            "fit_from_d5_d7": fit_57,
            "predicted_d9_per_round": pred_9,
            "simulated_d9_per_round": eps_full[9],
            "simulated_d9_shot_ci95": [lo9, hi9],
            "status": "a check of the fitted law one distance beyond the fit, not a proof of "
                      "scaling",
        },
    }
    # pooled baseline: the refined pair (seed 21) and this run (independent seeds), same model
    rb = refined["baseline (plausible, LRU 0.5)"]
    k5, n5 = rb["errors5"] + full[5]["errors"], 100_000 + full[5]["shots"]
    k7, n7 = rb["errors7"] + full[7]["errors"], 64_000 + full[7]["shots"]
    out["baseline_pooled_5_7"] = {
        "errors": {"5": k5, "7": k7}, "shots": {"5": n5, "7": n7},
        "per_round": {"5": per_round(k5 / n5, 5), "7": per_round(k7 / n7, 7)},
        "Lambda_5_7": ratio_ci(k5, n5, 5, k7, n7, 7),
        "Lambda_7_9": ratio_ci(full[7]["errors"], full[7]["shots"], 7, full[9]["errors"],
                               full[9]["shots"], 9),
    }
    # ablations (metric 6, and the twirl correction)
    abl = {
        # the leakage part of the CZ error is removed, not converted to depolarising
        "no leakage (no CZ leakage)": replace(base, p_leak_cz=0.0,
                                              cz_coherent=base.cz_coherent - base.p_leak_cz),
        "no correlated ZZ": replace(base, p_zz=0.0),
        "quasi-static gate term x2.5 (trajectory correction)": replace(
            base, quasi_rms_hz=base.quasi_rms_hz * math.sqrt(2.5)),
    }
    out["ablations"] = {}
    for name, isl in abl.items():
        print(name, flush=True)
        rr = run(isl, (5, 7), SEED + 100)
        e = {d: r["per_round"] for d, r in rr.items()}
        out["ablations"][name] = {
            "runs": rr,
            "report": report(e, isl.round_time(), matched_physical(base), counts=counts(rr)),
        }
    # shares of the baseline error at each distance (independent seeds: a statistical estimate)
    nl = out["ablations"]["no leakage (no CZ leakage)"]["runs"]
    nz = out["ablations"]["no correlated ZZ"]["runs"]
    out["metric6_shares"] = {
        str(d): {"leakage_share": 1 - nl[d]["per_round"] / full[d]["per_round"],
                 "correlated_zz_share": 1 - nz[d]["per_round"] / full[d]["per_round"]}
        for d in (5, 7)}
    return out


def single_distance(rows: list[dict[str, Any]], label: str) -> list[dict[str, Any]]:
    """Metrics 1-3, 5 and 7 for single-distance codes (Lambda and scaling undefined)."""
    out = []
    for r in rows:
        eps = r["eps_round"]
        base = r.get("baseline", {}).get("illuminated_13C", r.get("baseline_same_time"))
        out.append({
            "source": label,
            "design": r.get("design", r.get("label")),
            "1_physical_error_matched_time": base,
            "2_logical_error_per_cycle": eps,
            "2_upper_95": r["eps_round_upper"],
            "3_logical_error_rate_per_s": eps / r["round_time_s"],
            "t_cycle_s": r["round_time_s"],
            "4_suppression_ratio": "undefined: one distance only",
            "5_statistics": "fit over 1-3 rounds; upper bound from Wilson intervals",
            "6_leakage": "electron +1 leakage sampled per shot (init and thermal); readout "
                         "back-action is correlated across all data (one electron)",
            "7_break_even": {"achieved": (not r["saturated"]) and r["eps_round_upper"] < base,
                             "margin": (0.0 if r["saturated"]
                                        else base / eps if eps > 0 else math.inf),
                             "saturated": r["saturated"]},
            "8_predicted_scaling": "undefined: no distance family (inter-register links "
                                   "unspecified)",
        })
    return out


def main() -> None:
    t0 = time.time()
    cc = json.loads((DATA / "candidate_c.json").read_text())
    arch = json.loads((DATA / "archsearch.json").read_text())
    ab = json.loads((DATA / "candidates_ab.json").read_text())
    grid = json.loads((DATA / "candidates_ab_grid.json").read_text())
    traj = json.loads((DATA / "trajectory_crosscheck.json").read_text())
    out: dict[str, Any] = {
        "definitions": "alphaqchip.phase2.metrics (docstring); Lambda is always "
                       "eps_L(d)/eps_L(d+2), never p_th/p_eff",
        "seed": SEED, "shots": SHOTS,
    }
    out["candidate_C_5K_island"] = candidate_c(cc)
    survivors = [r for r in arch["evaluated"] if not r["saturated"]]
    best = sorted(survivors, key=lambda r: -r["margin_vs_illuminated"])[:6]
    out["candidate_B_NV_best"] = single_distance(best, "archsearch.json")
    out["candidate_A_PL6"] = single_distance(grid["pl6_backaction_proxy"],
                                             "candidates_ab_grid.json (NV back-action proxy)")
    out["candidate_A_PL6_zero_backaction_conditional"] = single_distance(
        ab["pl6"], "candidates_ab.json (zero back-action: unphysical for strong coupling)")
    out["trajectory_vs_twirl"] = [
        {**r, "ratio": (r["trajectories"] / r["twirled_stim"]) if r["twirled_stim"] else None}
        for r in traj]
    out["runtime_s"] = time.time() - t0
    (DATA / "qec_metrics.json").write_text(json.dumps(out, indent=1, default=float))
    print(f"done in {out['runtime_s']:.0f} s", flush=True)


if __name__ == "__main__":
    main()
