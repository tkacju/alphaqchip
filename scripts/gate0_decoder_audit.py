"""Experimental Gate 0, WS1: the d = 3 correlated-error decoder artefact, fixed and audited.

**Parts:**
- **A. Minimal reproduction** (exact, no sampling): d = 3 X memory, one round, data Z 6.6e-3
  plus nearest-neighbour ZZ 1e-4, nothing else. The DEM's conflicting parallel edges are
  listed, with the label each merge rule keeps.
- **B. Three independently implemented decoders, exactly** (d = 3, 1-2 rounds; minimal,
  island and standard noise):
  - the optimal syndrome-table decoder (``qec.exact_ml``);
  - the corrected matching graph (``qec.dem_matching``, mode "ml");
  - pymatching's own merge (mode "legacy").
- **C. Census** of every circuit builder that feeds a matching decoder: which ones have
  parallel edges with conflicting labels, at which distances.
- **D. Historical d = 3 points rerun with their original seeds and shots:**
  - legacy mode must reproduce the committed number exactly;
  - the corrected value is computed under the same seeds;
  - Lambda 3->5 is recomputed with the committed d = 5 value, which is unchanged because the
    graphs are identical at d = 5 (part C, and checked directly for one case).
  Sources: Phase II baseline, the Phase III repair scenario at 25 nm every round, and the
  architecture-program Stage 3 scenarios (surface and repetition).
- **E. The independent frame simulator** (Phase IV) against Stim + corrected matching at
  d = 3, with Phase IV's seeds and shots.

Output: docs/experimental_gate0/data/decoder_correction.json.
Usage: PYTHONPATH=src python scripts/gate0_decoder_audit.py [--quick]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from alphaqchip.arch.qec_sim import NoiseParams, memory_point, repetition_memory, surface_memory
from alphaqchip.phase2.metrics import ratio_ci
from alphaqchip.qec import dem_matching as dm
from alphaqchip.qec import exact_ml as ex
from alphaqchip.qec.correlated import per_round

OUT = Path("docs/experimental_gate0/data")
MINIMAL = NoiseParams(p2_depol=0.0, p2_dephase=0.0, p1=0.0, data_z=6.6e-3, data_x=0.0,
                      data_depol=0.0, p_meas=0.0, p_init=0.0, p_zz=1e-4, label="minimal")
STANDARD = NoiseParams(p2_depol=4e-3, p2_dephase=1e-3, p1=1e-3, data_z=8e-3, data_x=1e-3,
                       data_depol=1e-3, p_meas=5e-3, p_init=5e-3, label="standard (no ZZ)")


def island_noise() -> NoiseParams:
    from phase2_candidate_c import Island

    n, _ = Island().channels()
    return replace(n, label="Phase II-IV island base")


def conflict_summary(dem: Any) -> dict[str, Any]:
    c = dm.label_conflicts(dem)
    differ = [x for x in c if x["labels_differ"]]
    minority = [1.0 - max(x["p_label_given_fire"].values()) for x in c]
    return {"conflicting_symptoms": len(c), "legacy_label_wrong": len(differ),
            "max_minority_given_fire": max(minority, default=0.0)}


def part_a() -> dict[str, Any]:
    dem = surface_memory(3, 1, MINIMAL).detector_error_model(decompose_errors=True)
    joint = ex.joint_distribution(dem)
    return {
        "noise": asdict(MINIMAL), "d": 3, "rounds": 1,
        "conflicts": dm.label_conflicts(dem),
        "exact_failure_per_shot": {
            "legacy (pymatching merge)": ex.decoder_failure(
                dem, dm.matching_from_dem(dem, "legacy"), joint),
            "ml (corrected merge)": ex.decoder_failure(dem, dm.matching_from_dem(dem, "ml"), joint),
            "optimal (syndrome table)": ex.optimal_failure(joint),
        },
    }


def part_b() -> list[dict[str, Any]]:
    rows = []
    for nn in (MINIMAL, replace(MINIMAL, p_zz=0.0, label="minimal, no ZZ"), island_noise(),
               replace(island_noise(), p_zz=0.0, label="island, no ZZ"), STANDARD):
        for rounds in (1, 2):
            dem = surface_memory(3, rounds, nn).detector_error_model(decompose_errors=True)
            joint = ex.joint_distribution(dem)
            opt = ex.optimal_failure(joint)
            ml = ex.decoder_failure(dem, dm.matching_from_dem(dem, "ml"), joint)
            leg = ex.decoder_failure(dem, dm.matching_from_dem(dem, "legacy"), joint)
            rows.append({"noise": nn.label, "d": 3, "rounds": rounds,
                         "detectors": int(dem.num_detectors), "optimal": opt, "ml": ml,
                         "legacy": leg, "ml_over_optimal": ml / opt,
                         "legacy_over_optimal": leg / opt, **conflict_summary(dem)})
            print("B", nn.label, rounds, f"opt {opt:.4e} ml {ml:.4e} legacy {leg:.4e}",
                  flush=True)
    return rows


def part_c() -> list[dict[str, Any]]:
    from deep_simulation_qec import build as deep_build

    from alphaqchip.qec.correlated import MemoryChannels, build_memory
    from alphaqchip.qec.noise_model import CircuitNoiseModel
    from alphaqchip.qec.nv_rt_register import (
        NoiseSampler,
        NVRTParams,
        Readout,
        build_css,
        ideal_register,
        rotated_surface_code,
    )
    from alphaqchip.qec.stim_adapter import build_memory_circuit

    rows: list[dict[str, Any]] = []

    def add(pipeline: str, used_by: str, d: int, case: str, dem: Any) -> None:
        rows.append({"pipeline": pipeline, "used_by": used_by, "d": d, "case": case,
                     **conflict_summary(dem)})

    isl = island_noise()
    for label, nn in (("island ZZ 1e-4", isl), ("ZZ 1e-3", replace(isl, p_zz=1e-3)),
                      ("no ZZ", replace(isl, p_zz=0.0))):
        for d in (3, 5, 7, 9):
            add("arch.qec_sim.surface_memory", "arch stage 3 / adversarial, phase2.leakage, "
                "phase3 island LRU, phase4 island_sampler", d, label,
                surface_memory(d, d, nn).detector_error_model(decompose_errors=True))
            add("arch.qec_sim.repetition_memory", "arch stage 3", d, label,
                repetition_memory(d, d, nn).detector_error_model(decompose_errors=True))
    ch = MemoryChannels(depolarize1=1e-3, depolarize2=5e-3, idle=3e-3, measure=5e-3,
                        reset=5e-3, split=(0.1, 0.1, 0.8))
    chd = {"depolarize1": 1e-3, "depolarize2": 5e-3, "idle": 3e-3, "measure": 5e-3,
           "reset": 5e-3, "split": (0.1, 0.1, 0.8)}
    cn = CircuitNoiseModel(p_1q=1e-3, p_2q=5e-3, p_meas=5e-3, p_reset=5e-3, p_idle=3e-3,
                           t_round_s=1e-6, idle_pauli=(0.1, 0.1, 0.8))
    for d in (3, 5):
        for b in ("x", "z"):
            for t in (False, True):
                add("qec.correlated.build_memory", "strict screens", d, f"{b} tailored={t}",
                    build_memory(ch, d, b, tailored=t).detector_error_model(
                        decompose_errors=True))
                add("scripts/deep_simulation_qec.build", "deep simulation", d,
                    f"{b} tailored={t}",
                    deep_build(chd, d, b, t).detector_error_model(decompose_errors=True))
            add("qec.stim_adapter.build_memory_circuit", "StimMatchingEstimator", d, b,
                build_memory_circuit(cn, d, d, b).detector_error_model(decompose_errors=True))
    from verify_best_results import build_circuit as verify_build

    vch = {"depolarize1": 1e-3, "depolarize2": 5e-3, "idle": 3e-3, "measure": 5e-3,
           "reset": 5e-3}
    for d in (3, 5):
        for b in ("x", "z"):
            for pl in (None, (3e-4, 3e-4, 2.4e-3)):
                add("scripts/verify_best_results.build_circuit",
                    "PR #9 verification (PR #12 phase-0 prerequisite)", d,
                    f"{b} pauli={pl is not None}",
                    verify_build(vch, d, b, pl).detector_error_model(decompose_errors=True))
    code = rotated_surface_code(3)
    prm = NVRTParams(ideal_register(code.n, 10e3), Readout("b", 0.02, 300, 6e-6), p_plus=0.1,
                     p_minus=0.05)
    for b in ("x", "z"):
        for r in (1, 2, 3):
            _, indep = build_css(code, prm, r, b, NoiseSampler(prm, np.random.default_rng(1)))
            add("qec.nv_rt_register.build_css", "room-temperature NV register", 3,
                f"{b} rounds={r}", indep.detector_error_model(
                    decompose_errors=True, ignore_decomposition_failures=True))
    return rows


def rerun_leaky(isl: Any, d: int, shots: int, seed: int, mode: str) -> dict[str, Any]:
    from alphaqchip.phase2.leakage import leaky_memory

    n, lk = isl.channels()
    with dm.forced_mode(mode):
        r = leaky_memory(n, lk, d, d, shots, seed=seed)
    return {"errors": int(r["errors"]), "shots": int(r["shots"]),
            "per_round": float(r["per_round"])}


def lam_row(name: str, source: str, hist: dict[str, Any], leg: dict[str, Any],
            ml: dict[str, Any], k5: int, n5: int) -> dict[str, Any]:
    lam_hist = ratio_ci(hist["errors"], hist["shots"], 3, k5, n5, 5)
    lam_ml = ratio_ci(ml["errors"], ml["shots"], 3, k5, n5, 5)
    return {"case": name, "source": source, "historical_d3": hist,
            "legacy_rerun_d3": leg,
            "legacy_reproduces_exactly": (leg["errors"], leg["shots"])
            == (hist["errors"], hist["shots"]),
            "corrected_d3": ml, "d5_committed": {"errors": k5, "shots": n5},
            "Lambda_3_5_historical": lam_hist, "Lambda_3_5_corrected": lam_ml}


def part_d(quick: bool) -> list[dict[str, Any]]:
    rows = []
    # Phase II baseline (scripts/phase2_qec_metrics.py: SEED 20261015, d = 3 at 150k shots)
    from phase2_candidate_c import Island

    q2 = json.loads(Path("docs/phase2/data/qec_metrics.json").read_text())
    b2 = q2["candidate_C_5K_island"]["baseline_d3_to_d9"]["runs"]
    hist = {k: b2["3"][k] for k in ("errors", "shots", "per_round")}
    k5, n5 = int(b2["5"]["errors"]), int(b2["5"]["shots"])
    shots = 150_000 if not quick else 30_000
    leg = rerun_leaky(Island(), 3, shots, 20261015 + 3, "legacy")
    ml = rerun_leaky(Island(), 3, shots, 20261015 + 3, "ml")
    rows.append(lam_row("Phase II plausible baseline", "docs/phase2/data/qec_metrics.json "
                        "candidate_C_5K_island.baseline_d3_to_d9", hist, leg, ml, k5, n5))
    print("D phase2", leg, ml, flush=True)
    # Phase III: explicit repair at 25 nm every round (scripts/phase3_island_lru.py)
    from phase3_island_lru import IslandLRU

    q3 = json.loads(Path("docs/phase3/data/island_lru.json").read_text())
    op = q3["operating_point"]
    sp = op["spectator_by_r"]["25.0"]
    base = Island()
    k_sub = max(1.0, math.sqrt(3) / 2 * (25.0 / base.pitch_nm) ** 2 / base.n_classes)
    isl3 = IslandLRU(lru=0.0, lru_every=1, lru_repair=op["repair"],
                     lru_induced_leak=op["induced_isolated"] + sp["induced"],
                     lru_disturb=op["disturb"], lru_spectator=sp["spectator"],
                     t_lru_layer=k_sub * (op["t_coherent"] + 5e-6))
    s3 = q3["scenarios"]["R_LRU 25 nm, every 1 rounds"]
    hist3 = {"errors": int(s3["errors"]["3"]), "shots": 120_000,
             "per_round": float(s3["per_round"]["3"])}
    seed3 = 20261017 + 7 * 1 + 25 + 3
    shots3 = 120_000 if not quick else 24_000
    leg3 = rerun_leaky(isl3, 3, shots3, seed3, "legacy")
    ml3 = rerun_leaky(isl3, 3, shots3, seed3, "ml")
    rows.append(lam_row("Phase III repair 25 nm every round", "docs/phase3/data/"
                        "island_lru.json scenarios", hist3, leg3, ml3,
                        int(s3["errors"]["5"]), 80_000))
    print("D phase3", leg3, ml3, flush=True)
    # architecture program Stage 3 (scripts/arch_stage3.py: memory_point seed 1, adaptive)
    from arch_stage3 import scenarios

    st = json.loads(Path("docs/arch_program/data/stage3.json").read_text())["scenarios"]
    names = list(scenarios().items())
    if quick:
        names = names[:2]
    for name, n in names:
        for code in ("surface", "repetition"):
            pts = {p["d"]: p for p in st[name][code]["points"]}
            hist = {k: pts[3][k] for k in ("errors", "shots", "per_round")}
            res = {}
            for mode in ("legacy", "ml"):
                with dm.forced_mode(mode):
                    r = memory_point(code, 3, n, max_shots=600_000, target_errors=400)
                res[mode] = {k: r[k] for k in ("errors", "shots", "per_round")}
            row = lam_row(f"Stage 3 {name} ({code})", "docs/arch_program/data/stage3.json",
                          hist, res["legacy"], res["ml"], int(pts[5]["errors"]),
                          int(pts[5]["shots"]))
            if code == "repetition":  # the repetition code adds d x data_x unprotected flips
                extra3, extra5 = 3 * n.data_x, 5 * n.data_x
                e5 = pts[5]["per_round"]
                row["Lambda_3_5_historical"] = {"Lambda": hist["per_round"] / e5}
                row["Lambda_3_5_corrected"] = {"Lambda": res["ml"]["per_round"] / e5}
                row["note"] = (f"per_round includes {extra3:.2e} (d = 3) and {extra5:.2e} "
                               "(d = 5) unprotected bit flips; Lambda without an interval")
            rows.append(row)
            print("D stage3", name, code, res, flush=True)
    # d = 5 identity: the graphs coincide, so the same seed gives the same errors
    base_n = scenarios()["baseline"]
    same = {}
    for mode in ("legacy", "ml"):
        with dm.forced_mode(mode):
            r = memory_point("surface", 5, base_n, max_shots=600_000, target_errors=400)
        same[mode] = (int(r["errors"]), int(r["shots"]))
    rows.append({"case": "d = 5 identity check (Stage 3 baseline, surface)",
                 "legacy": same["legacy"], "ml": same["ml"],
                 "identical": same["legacy"] == same["ml"]})
    return rows


def part_e(quick: bool) -> dict[str, Any]:
    q4 = json.loads(Path("docs/phase4/data/independent_qec.json").read_text())
    rows = q4["frames_vs_stim_no_leakage"]
    out = {}
    for label, nn in (("base", island_noise()),
                      ("no ZZ", replace(island_noise(), p_zz=0.0))):
        r = rows[label]["3"]
        shots = int(r["stim"]["shots"]) // (4 if quick else 1)
        circ = surface_memory(3, 3, nn)
        det, obs = circ.compile_detector_sampler(seed=20261014 + 100 + 3).sample(
            shots, separate_observables=True)
        res = {}
        for mode in ("legacy", "ml"):
            m = dm.matching_from_circuit(circ, mode)
            k = int(np.sum(np.any(m.decode_batch(det) != obs, axis=1)))
            res[mode] = {"errors": k, "shots": shots, "per_round": per_round(k / shots, 3)}
        out[label] = {"frames_committed": r["frames"], "stim_committed": r["stim"],
                      "stim_legacy_rerun": res["legacy"], "stim_ml": res["ml"],
                      "legacy_reproduces_exactly": res["legacy"]["errors"] == r["stim"]["errors"]
                      if not quick else None}
        print("E", label, res, flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    out: dict[str, Any] = {"A_minimal_reproduction": part_a()}
    out["B_exact_three_decoders"] = part_b()
    out["C_census"] = part_c()
    out["D_historical_d3_reruns"] = part_d(args.quick)
    out["E_frames_vs_corrected_stim"] = part_e(args.quick)
    out["runtime_s"] = time.time() - t0
    OUT.mkdir(parents=True, exist_ok=True)
    name = "decoder_correction_quick.json" if args.quick else "decoder_correction.json"
    (OUT / name).write_text(json.dumps(out, indent=1, default=float))
    print("wrote", OUT / name, f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
