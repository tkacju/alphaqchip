"""NV vertical slice of the room-temperature logical-qubit program (Phases 4-7).

Runs the NV architecture-A register (central electron, nuclear data, nuclear readout ancilla)
through the pre-registered verification gate v1. Two parameter sets:
- realistic: computed lattice register, computed optical initialisation, measured Dréau 2013
  readout;
- bound: ideal selective gates, perfect initialisation, error-free 300-repetition readout.

Then it runs a sensitivity ladder from realistic toward the bound and the required electron T1.

Output: results/rt_program/nv_slice.json and nv_slice.md.

Usage:
  PYTHONPATH=src python scripts/rt_nv_slice.py            # full run (about 30 min on 8 CPUs)
  PYTHONPATH=src python scripts/rt_nv_slice.py --quick    # smoke run
"""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    PHASE_FLIP,
    READOUT_DREAU,
    NoiseSampler,
    NVRTParams,
    Readout,
    Register,
    baseline_dark,
    baseline_illuminated,
    evaluate,
    fit_rounds,
    ideal_register,
    init_populations,
    rotated_surface_code,
    round_time,
    run_css,
    subregister,
)
from alphaqchip.spin.nv_dd_gates import lattice_register
from alphaqchip.verification import SetResult, score

OUT = Path("results/rt_program")
SEED = 20261011
READOUT_BOUND = Readout(
    "bound_300_whatif", 0.0, 300, 6e-6, 1e-6, "what-if: error-free, 300 repetitions"
)


def environment() -> dict[str, Any]:
    import pymatching
    import qutip
    import scipy
    import stim

    try:
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        commit = "unknown"
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "stim": stim.__version__,
        "pymatching": pymatching.__version__,
        "qutip": qutip.__version__,
        "commit": commit,
    }


def computed_register(seeds: range) -> tuple[Register, dict[str, Any]]:
    """The lattice register (natural abundance) with the shortest five-qubit round among
    ``seeds`` (a design choice in the platform's favour, recorded)."""
    best: tuple[float, dict[str, Any]] | None = None
    tried = []
    for s in seeds:
        reg = lattice_register(s)
        if not reg["ok"]:
            tried.append({"seed": s, "ok": False})
            continue
        t = sum(
            sum(reg["gates"][q]["duration"] for q, op in enumerate(st) if op != "I")
            for st in FIVE_QUBIT.stabilizers
        )
        tried.append({"seed": s, "ok": True, "gate_time_per_round_s": t})
        if best is None or t < best[0]:
            best = (t, reg)
    assert best is not None
    reg = best[1]
    register = Register(
        label=f"lattice_seed{reg['seed']}",
        a_par=tuple(reg["a_par_hz"]),
        a_perp=tuple(reg["a_perp_hz"]),
        gate_time=tuple(g["duration"] for g in reg["gates"]),
        gate_target_error=tuple(g["target_error"] for g in reg["gates"]),
        gate_spectator_error=tuple(tuple(g["spectator_error"]) for g in reg["gates"]),
        provenance=(
            "computed: natural-abundance lattice, point-dipole couplings, DD CROTs at "
            "0.62 T with 0.1 ns timing (alphaqchip.spin.nv_dd_gates); bath 13C not spectators"
        ),
    )
    return register, {"selected": reg, "tried": tried}


def set_result(
    res: dict[str, Any],
    d3: float | None = None,
    d5: float | None = None,
    readout_prov: str = "measured",
    enc_prov: str = "measured",
) -> SetResult:
    t = res["round_time_s"]
    return SetResult(
        eps_prep=res["eps_prep"],
        eps_round=res["eps_round"],
        eps_round_upper=res["eps_round_upper"],
        saturated=res["saturated"],
        round_time_s=t,
        baseline_best=baseline_illuminated(t, 0.87),
        baseline_best_weakest=baseline_illuminated(t, 0.82),
        baseline_other={"dark_13C_B1": baseline_dark(t)},
        readout_provenance=readout_prov,
        encoding_provenance=enc_prov,
        eps_round_d3=d3,
        eps_round_d5=d5,
    )


def data_error_per_round(code: Any, prm: NVRTParams, seed: int) -> float:
    """Per-round Z error of one data qubit under the same schedule (pseudo-threshold reference)."""
    smp = NoiseSampler(prm, np.random.default_rng(seed))
    parity = 1.0  # product of (1 - 2 p): an even number of flips cancels
    for s in code.stabilizers:
        m = smp.marginals([i for i, op in enumerate(s) if op != "I"], 100_000)
        parity *= (1 - 2 * m["data_z_dark"]) * (1 - 2 * m["data_z_readout"])
    return 0.5 * (1.0 - parity)


def css_eps_round(
    code: Any, prm: NVRTParams, shots: int, seed: int, rounds=(1, 2, 3)
) -> dict[str, Any]:
    out: dict[str, Any] = {"code": code.name, "round_time_s": round_time(code, prm)}
    worst = 0.0
    for b in ("x", "z"):
        pts = [run_css(code, prm, R, b, shots, seed + 17 * R) for R in rounds]
        e0, er, sat = fit_rounds([p["p"] for p in pts], list(rounds))
        out[b] = {"points": pts, "eps_prep": e0, "eps_round": er, "saturated": sat}
        worst = max(worst, er)
    out["eps_round"] = worst
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    train, test = (100_000, 50_000) if args.quick else (1_500_000, 200_000)
    css_shots = 20_000 if args.quick else 200_000
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.time()
    log: dict[str, Any] = {
        "environment": environment(),
        "gate_version": 1,
        "seed": SEED,
        "shots": {"train": train, "test": test, "css": css_shots},
    }

    p0, pm, pp = init_populations(50e6)
    p0_10, pm_10, pp_10 = init_populations(10e6)
    log["init_populations"] = {
        "excitation_50_per_us": [p0, pm, pp],
        "excitation_10_per_us": [p0_10, pm_10, pp_10],
        "provenance": "computed (Robledo 2011 rate model)",
    }
    register, reg_info = computed_register(range(1, 11) if not args.quick else range(1, 3))
    log["computed_register"] = reg_info

    realistic = NVRTParams(register, READOUT_DREAU, p_plus=pp, p_minus=pm, label="realistic")
    a_scan = (2e3, 3e3, 5e3, 7e3, 10e3, 15e3, 20e3, 30e3, 50e3)

    def bound(a: float, n: int = 5) -> NVRTParams:
        return NVRTParams(
            ideal_register(n, a),
            READOUT_BOUND,
            p_plus=0.0,
            p_minus=0.0,
            label=f"bound_{a / 1e3:g}k",
        )

    results: dict[str, Any] = {}

    def run(name: str, code: Any, prm: NVRTParams, rounds=(1, 2, 3)) -> dict[str, Any]:
        t0 = time.time()
        if prm.register.n != code.n:
            prm = replace(prm, register=subregister(prm.register, code.n))
        r = evaluate(code, prm, rounds=rounds, train_shots=train, test_shots=test, seed=SEED)
        r["data_error_per_round"] = data_error_per_round(code, prm, SEED)
        r["baselines"] = {
            "B1_dark": baseline_dark(r["round_time_s"]),
            "B2_best_central": baseline_illuminated(r["round_time_s"], 0.87),
            "B2_best_weakest": baseline_illuminated(r["round_time_s"], 0.82),
        }
        results[name] = r
        print(
            f"[{time.time() - t_start:6.0f}s] {name:38s} t_round {r['round_time_s'] * 1e3:8.2f} "
            "ms  "
            f"eps_prep {r['eps_prep']:.3f}  eps_round {r['eps_round']:.4f} (<= "
            f"{r['eps_round_upper']:.4f})"
            f"{' SAT' if r['saturated'] else ''}  data/round {r['data_error_per_round']:.3f}  "
            f"B2 {r['baselines']['B2_best_weakest']:.4f}  ({time.time() - t0:.0f}s)",
            flush=True,
        )
        return r

    # 1. realistic and bound, both codes
    for code in (PHASE_FLIP, FIVE_QUBIT):
        run(f"{code.name}/realistic", code, realistic)
        run(f"{code.name}/realistic_init10", code, replace(realistic, p_plus=pp_10, p_minus=pm_10))
        for a in a_scan:
            run(f"{code.name}/bound_{a / 1e3:g}kHz", code, bound(a))
    best_a = min(a_scan, key=lambda a: results[f"five_qubit/bound_{a / 1e3:g}kHz"]["eps_round"])
    log["best_bound_coupling_hz"] = best_a

    # 2. sensitivity ladder: realistic -> bound, one change at a time (five-qubit)
    ladder = [
        ("realistic", realistic),
        ("+ perfect init", replace(realistic, p_plus=0.0, p_minus=0.0)),
        (
            "+ perfect init + bound readout",
            replace(realistic, p_plus=0.0, p_minus=0.0, readout=READOUT_BOUND),
        ),
        ("+ ... + ideal gates (bound)", bound(best_a)),
        ("bound x T1 10", replace(bound(best_a), t1=10 * 6e-3, t2_dd=20 * 6e-3)),
    ]
    for name, prm in ladder:
        run(f"five_qubit/ladder/{name}", FIVE_QUBIT, prm)

    # 3. required electron T1 (bound set): for each T1, the best coupling A, vs the best memory
    t1_scan: dict[str, Any] = {}
    for f in (1, 3, 10, 30, 100, 300, 1000):
        rows = {}
        for a in (1e3, 2e3, 3e3, 5e3, 10e3, 20e3):
            prm = replace(bound(a), t1=f * 6e-3, t2_dd=2 * f * 6e-3)
            r = evaluate(
                FIVE_QUBIT,
                prm,
                rounds=(1, 2, 3),
                train_shots=max(train // 4, 100_000),
                test_shots=max(test // 2, 50_000),
                seed=SEED,
            )
            rows[f"{a / 1e3:g}kHz"] = {
                "eps_round": r["eps_round"],
                "eps_round_upper": r["eps_round_upper"],
                "round_time_s": r["round_time_s"],
                "saturated": r["saturated"],
                "B2_weakest": baseline_illuminated(r["round_time_s"], 0.82),
                "B2_central": baseline_illuminated(r["round_time_s"], 0.87),
            }
        best = min(rows.items(), key=lambda kv: kv[1]["eps_round_upper"] - kv[1]["B2_weakest"])
        t1_scan[f"x{f}"] = {
            "t1_s": f * 6e-3,
            "by_coupling": rows,
            "best": best[0],
            "break_even_vs_weakest": best[1]["eps_round_upper"] < best[1]["B2_weakest"],
        }
        print(
            f"[{time.time() - t_start:6.0f}s] T1 x{f:5d}: best A {best[0]:>6s} eps_round<= "
            f"{best[1]['eps_round_upper']:.4f} "
            f"vs B2 weakest {best[1]['B2_weakest']:.4f} -> break-even "
            f"{t1_scan[f'x{f}']['break_even_vs_weakest']}",
            flush=True,
        )
    log["t1_scan"] = t1_scan

    # 4. distance scaling (surface d = 3, 5) on the star register:
    #    bound, and realistic noise with ideal gates
    css: dict[str, Any] = {}
    for label, mk in (
        ("bound", lambda n: bound(best_a, n)),
        (
            "realistic_noise_ideal_gates",
            lambda n: NVRTParams(ideal_register(n, best_a), READOUT_DREAU, p_plus=pp, p_minus=pm),
        ),
    ):
        for d in (3, 5):
            code = rotated_surface_code(d)
            t0 = time.time()
            css[f"{label}/d{d}"] = css_eps_round(code, mk(code.n), css_shots, SEED)
            print(
                f"[{time.time() - t_start:6.0f}s] surface d={d} {label}: eps_round "
                f"{css[f'{label}/d{d}']['eps_round']:.4f} "
                f"t_round {css[f'{label}/d{d}']['round_time_s'] * 1e3:.1f} ms "
                f"({time.time() - t0:.0f}s)",
                flush=True,
            )
    log["surface"] = css

    # 5. gate scoring (five-qubit code is the design; surface codes for C5)
    rr = results["five_qubit/realistic"]
    bb = results[f"five_qubit/bound_{best_a / 1e3:g}kHz"]
    s_real = set_result(
        rr,
        css["realistic_noise_ideal_gates/d3"]["eps_round"],
        css["realistic_noise_ideal_gates/d5"]["eps_round"],
    )
    s_bound = set_result(
        bb, css["bound/d3"]["eps_round"], css["bound/d5"]["eps_round"], readout_prov="what-if"
    )
    verdict = score(s_real, s_bound)
    verdict["claims"]["threshold_crossing"] = {
        "realistic": (not rr["saturated"]) and rr["eps_round"] < rr["data_error_per_round"],
        "bound": (not bb["saturated"]) and bb["eps_round"] < bb["data_error_per_round"],
        "definition": "eps_round below the per-round Z error of one data qubit under the same "
        "schedule",
    }
    log["verdict_five_qubit"] = verdict
    log["results"] = results
    log["runtime_s"] = time.time() - t_start
    (OUT / "nv_slice.json").write_text(json.dumps(log, indent=1, default=float))
    write_markdown(log)
    print(json.dumps(verdict, indent=1, default=float))


def write_markdown(log: dict[str, Any]) -> None:
    res = log["results"]
    lines = [
        "# NV architecture A at room temperature: QEC slice",
        "",
        f"Gate version {log['gate_version']}; seed {log['seed']}; commit "
        f"{log['environment']['commit']}; "
        f"runtime {log['runtime_s'] / 60:.1f} min.",
        "",
        "| run | t_round (ms) | eps_prep | eps_round (95% upper) | data error/round | B1 dark | "
        "B2 best (weakest) |",
        "|---|---|---|---|---|---|---|",
    ]
    for name, r in res.items():
        b = r["baselines"]
        lines.append(
            f"| {name} | {r['round_time_s'] * 1e3:.2f} | {r['eps_prep']:.3f} | "
            f"{r['eps_round']:.4f} "
            f"({r['eps_round_upper']:.4f}){' sat' if r['saturated'] else ''} | "
            f"{r['data_error_per_round']:.3f} | "
            f"{b['B1_dark']:.3f} | {b['B2_best_weakest']:.4f} |"
        )
    lines += [
        "",
        "## Surface codes on the star register",
        "",
        "| set / d | t_round (ms) | eps_round |",
        "|---|---|---|",
    ]
    for k, v in log["surface"].items():
        lines.append(f"| {k} | {v['round_time_s'] * 1e3:.1f} | {v['eps_round']:.4f} |")
    lines += ["", "## Verdict (five-qubit code)", ""]
    for c in log["verdict_five_qubit"]["criteria"]:
        lines.append(f"- **{c['criterion']}: {c['status']}** — {c['reason']}")
    lines.append(f"- build candidate: {log['verdict_five_qubit']['build_candidate']}")
    (OUT / "nv_slice.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
