"""SiC PL6 and N@C60 (incl. derivatives) slices of the room-temperature program (Phases 4-7).

PL6 has no demonstrated room-temperature single-shot readout or nuclear register in the
evidence base. So only its bound set is computed: the NV architecture-A machinery with PL6's
measured T1, every unknown error source zero, and no readout back-action (its photophysics is
unknown). The best demonstrated room-temperature PL6 memory, the electron Hahn T2 = 23.2 us, is
the baseline.

N@C60 at room temperature is the strict pipeline's own domain. Its bound, screens and
device-level QEC come from the reproduced baseline (results/baseline_2026-10-11). The R4 round
time is recomputed with the strict evaluator. Derivatives have abstract-only evidence.

Output: results/rt_program/platform_slices.json and platform_slices.md.

    PYTHONPATH=src python scripts/rt_platform_slices.py [--quick]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
import warnings
from pathlib import Path
from typing import Any

from alphaqchip.evidence import load_evidence
from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    NVRTParams,
    Readout,
    evaluate,
    fit_rounds,
    ideal_register,
    rotated_surface_code,
    round_time,
    run_css,
)
from alphaqchip.verification import SetResult, score

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "rt_program"
SEED = 20261011


def pl6(quick: bool) -> dict[str, Any]:
    db = load_evidence()
    t1 = db.parameter("sic.pl6.T1.rt", "us") * 1e-6
    t2 = db.parameter("sic.pl6.T2_hahn.rt", "us") * 1e-6
    ro = Readout(
        "bound_300_whatif", 0.0, 300, 6e-6, 1e-6, "what-if: no RT single-shot readout known"
    )
    train, test = (100_000, 50_000) if quick else (1_000_000, 200_000)

    def prm(a: float, n: int = 5) -> NVRTParams:
        return NVRTParams(
            ideal_register(n, a),
            ro,
            t1=t1,
            gamma_over_omega=0.0,
            p_plus=0.0,
            p_minus=0.0,
            t2_dd=2 * t1,
            t_map=0.0,
            readout_backaction=False,
            label=f"pl6_bound_{a / 1e3:g}kHz",
        )

    def baseline(t: float) -> float:  # electron Hahn memory: the best RT PL6 memory known
        return 0.5 * (1.0 - math.exp(-t / t2))

    rows: dict[str, Any] = {}
    for a in (50e3, 100e3, 300e3, 1e6, 3e6):
        r = evaluate(
            FIVE_QUBIT, prm(a), rounds=(1, 2, 3), train_shots=train, test_shots=test, seed=SEED
        )
        r["baseline_electron_hahn"] = baseline(r["round_time_s"])
        rows[f"{a / 1e3:g}kHz"] = r
        print(
            f"PL6 bound A={a / 1e3:6g} kHz: t_round {r['round_time_s'] * 1e3:.3f} ms eps_prep "
            f"{r['eps_prep']:.4f} "
            f"eps_round {r['eps_round']:.4f} (<= {r['eps_round_upper']:.4f}) baseline "
            f"{r['baseline_electron_hahn']:.3f}",
            flush=True,
        )
    best = min(rows, key=lambda k: rows[k]["eps_round"])
    a_best = float(best.replace("kHz", "")) * 1e3
    css = {}
    for d in (3, 5):
        code = rotated_surface_code(d)
        p = prm(a_best, code.n)
        worst = 0.0
        pts = {}
        for b in ("x", "z"):
            pp = [run_css(code, p, R, b, 20_000 if quick else 200_000, SEED + R) for R in (1, 2, 3)]
            _, er, sat = fit_rounds([q["p"] for q in pp], [1, 2, 3])
            pts[b] = {"points": pp, "eps_round": er, "saturated": sat}
            worst = max(worst, er)
        css[f"d{d}"] = {"eps_round": worst, "round_time_s": round_time(code, p), **pts}
        print(f"PL6 bound surface d={d}: eps_round {worst:.4f}", flush=True)
    rb = rows[best]
    bound = SetResult(
        eps_prep=rb["eps_prep"],
        eps_round=rb["eps_round"],
        eps_round_upper=rb["eps_round_upper"],
        saturated=rb["saturated"],
        round_time_s=rb["round_time_s"],
        baseline_best=rb["baseline_electron_hahn"],
        baseline_best_weakest=rb["baseline_electron_hahn"],
        readout_provenance="unknown",
        encoding_provenance="unknown",
        eps_round_d3=css["d3"]["eps_round"],
        eps_round_d5=css["d5"]["eps_round"],
    )
    verdict = score(None, bound)
    return {
        "parameters": {
            "t1_s": t1,
            "t2_hahn_s": t2,
            "gamma_over_omega": "unknown -> 0 (bound)",
            "t_map": "unknown -> 0 (bound)",
            "readout": "unknown -> error 0, 300 repetitions, no back-action",
            "init": "unknown -> perfect",
        },
        "evidence_status": {
            "single_shot_readout_rt": db.by_id("sic.single_shot_readout.rt").provenance,
            "register_rt": "no room-temperature nuclear register in the evidence base",
            "ensemble_vs_single": "T1, T2, T2*, contrast are single-defect PL6 values (Li 2022)",
        },
        "bound_by_coupling": rows,
        "best_coupling": best,
        "surface": css,
        "verdict": verdict,
        "note": (
            "C4 compares with the PL6 electron's own Hahn memory (23.2 us), the only "
            "room-temperature "
            "PL6 memory in the evidence; beating it says little about a nuclear-memory baseline "
            "that "
            "has not been measured."
        ),
    }


def nc60() -> dict[str, Any]:
    sys.path.insert(0, str(ROOT / "scripts"))
    from verify_best_results import CASES, library_and_combo  # type: ignore[import-not-found]

    from alphaqchip.strict.evaluate import evaluate_strict
    from alphaqchip.strict.nc60 import build
    from alphaqchip.strict.search import SearchSettings

    audit = json.loads((ROOT / "results" / "baseline_2026-10-11" / "phase0_audit.json").read_text())
    lib, combo = library_and_combo(CASES["R4"])
    st = SearchSettings(target_errors=500).strict()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        res = evaluate_strict(build(combo, lib), st)
    t_round = res.t_round_s
    rows = audit["leakage_R4"]["inner, f_rank1 0"]["rows"]
    by_d = {}
    for r in rows:
        if r["leakage_reduction"]:
            by_d[r["d"]] = r["p_round"]
    db = load_evidence()
    t2_best = db.parameter("nc60.T2_hahn.cs2.300K", "us") * 1e-6  # CS2 solution: best RT memory
    base = 0.5 * (1.0 - math.exp(-(t_round or 0.0) / t2_best)) if t_round else float("nan")
    bound = SetResult(
        eps_prep=float("nan"),
        eps_round=by_d[3],
        eps_round_upper=by_d[3],
        saturated=False,
        round_time_s=t_round or float("nan"),
        baseline_best=base,
        baseline_best_weakest=base,
        readout_provenance="unknown",
        encoding_provenance="unknown",
        eps_round_d3=by_d[3],
        eps_round_d5=by_d[5],
    )
    verdict = score(None, bound)
    return {
        "R1_R5": audit["reproduction"],
        "R4_device_qec_p_round_by_distance": by_d,
        "R4_round_time_s": t_round,
        "R4_durations_requirement_s": audit["durations_R4"],
        "baseline": {
            "memory": "N@C60 electron Hahn T2 80 us (CS2 solution, transferred to the solid)",
            "error_over_round": base,
        },
        "verdict": verdict,
        "derivatives": {
            "N@C60-C9H8O": {
                "evidence": "abstract only (ChemRxiv 10.26434/chemrxiv.15006604/v1): T2 ~38 us, "
                "four-level control; not usable as parameters",
                "status": "insufficient_evidence",
            },
            "cocrystal ENF-PdTPP": {
                "evidence": "abstract only: T2 5.47 us at 250 K, addressable lines",
                "status": "insufficient_evidence",
            },
            "buckycatcher C60H28": {
                "evidence": "abstract only: D' ~14.8 MHz",
                "status": "insufficient_evidence",
            },
            "requirements_from_screens": [
                "static splitting D' >= 12.4 MHz (level-structure screen, R1-R4)",
                "single-molecule spin readout at room temperature (none demonstrated)",
                "a 2D frequency plan or dipolar decoupling (frequency-plan screen)",
                "Rabi frequency >= 12.5-17 MHz robust to a 1-2 MHz line spread (crowding screen)",
            ],
        },
        "note": (
            "N@C60 rows are the strict pipeline's room-temperature designs (300 K library). "
            "Device-level "
            "p_round comes from the 2026-10-11 deep simulation with zero-duration readout and "
            "partner "
            "operations (Phase 0 audit), i.e. a bound."
        ),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out = {
        "gate_version": 1,
        "seed": SEED,
        "pl6": pl6(args.quick),
        "nc60": nc60(),
        "runtime_s": None,
    }
    out["runtime_s"] = time.time() - t0
    (OUT / "platform_slices.json").write_text(json.dumps(out, indent=1, default=float))
    lines = ["# SiC PL6 and N@C60 slices at room temperature", ""]
    for plat in ("pl6", "nc60"):
        lines.append(f"## {plat}")
        for c in out[plat]["verdict"]["criteria"]:
            lines.append(f"- **{c['criterion']}: {c['status']}** — {c['reason']}")
        lines.append(f"- note: {out[plat]['note']}")
        lines.append("")
    (OUT / "platform_slices.md").write_text("\n".join(lines))
    print(json.dumps({k: out[k]["verdict"] for k in ("pl6", "nc60")}, indent=1, default=float))


if __name__ == "__main__":
    main()
