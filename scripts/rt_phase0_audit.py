#!/usr/bin/env python
"""Phase 0 of the room-temperature logical-qubit program: reproduce the strict N@C60
baseline and quantify the approximations that could improve it artificially.

1. Reproduce R1-R5 (bound, requirement, verdict) against the documented values of
   outputs/2026-10-10_verification-best-results.md (the 2026-10-10 baseline is not
   overwritten: results go to results/baseline_2026-10-11/).
2. The device screens (fast) of R1-R4: statuses as documented on 2026-10-11.
3. Optimistic approximations, quantified on R4:
   a. unknown durations set to zero: how long each undemonstrated step (readout of the
      N@C60 electron, partner initialisation, partner pulses) may take before R4 falls below
      threshold;
   b. ideal leakage removal: logical error with the S = 3/2 leakage left in place (no
      reduction step) against an ideal reduction step every round, correlated flips sampled.

    python scripts/rt_phase0_audit.py
"""

from __future__ import annotations

import json
import math
import sys
import time
import warnings
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
OUT = ROOT / "results" / "baseline_2026-10-11"

#: documented values (outputs/2026-10-10_verification-best-results.md, corrected model)
DOCUMENTED = {
    "R1": {"bound": 0.25},
    "R2": {"bound": 0.57},
    "R3": {"bound": 0.86},
    "R4": {"bound": 1.43, "requirement": 0.0024},
    "R5": {"invalid": True},
}


def reproduce() -> dict[str, Any]:
    from verify_best_results import CASES, library_and_combo, pipeline_trace

    from alphaqchip.strict.device_screens import ScreenSettings, nc60_hook
    from alphaqchip.strict.evaluate import evaluate_strict
    from alphaqchip.strict.nc60 import CombinationError, build
    from alphaqchip.strict.search import SearchSettings

    rows: dict[str, Any] = {}
    for name in ("R1", "R2", "R3", "R4", "R5"):
        t0 = time.time()
        trace = pipeline_trace(CASES[name])
        doc = DOCUMENTED[name]
        row: dict[str, Any] = {"documented": doc, "walltime_s": None}
        if "invalid" in trace:
            row.update({"invalid": trace["invalid"], "reproduced": doc.get("invalid", False)})
        else:
            bound = trace["bound"]
            row.update(
                {
                    "bound": bound,
                    "requirement": trace["requirement"],
                    "reproduced": abs(bound - doc["bound"]) <= 0.01 + 0.01 * doc["bound"],
                }
            )
            lib, combo = library_and_combo(CASES[name])
            st = SearchSettings(target_errors=500).strict()
            try:
                cand = build(combo, lib)
                hook = nc60_hook(combo, lib, ScreenSettings(detail="fast", qec="never"), st.physics)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    res = evaluate_strict(cand, st, device=hook)
                assert res.device is not None
                row["screens"] = {r.name: r.status for r in res.device.results}
                row["candidate_status"] = res.candidate_status
            except CombinationError as exc:
                row["screens"] = {"invalid": str(exc)}
        row["walltime_s"] = time.time() - t0
        rows[name] = row
        print(
            f"{name}: {row.get('bound', row.get('invalid'))} reproduced={row['reproduced']}",
            flush=True,
        )
    return rows


def durations() -> dict[str, Any]:
    """Longest duration of each undemonstrated step of R4 (others perfect and instantaneous)."""
    from verify_best_results import CASES, library_and_combo

    from alphaqchip.strict.evaluate import single_duration_requirements
    from alphaqchip.strict.nc60 import build
    from alphaqchip.strict.search import SearchSettings

    lib, combo = library_and_combo(CASES["R4"])
    st = SearchSettings(target_errors=500).strict()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        req = single_duration_requirements(build(combo, lib), st)
    return {
        k: (None if v is None else (v if math.isfinite(v) else "not limiting"))
        for k, v in req.items()
    }


def leakage(shots: dict[int, int] | None = None) -> dict[str, Any]:
    """R4 at its device-level noise (S = 3/2 statistics, correlated flips), CSS X memory, with
    and without leakage reduction."""
    from verify_best_results import CASES, library_and_combo

    from alphaqchip.qec.correlated import FlipModel, MemoryChannels, sample_memory
    from alphaqchip.spin import device_sim as ds
    from alphaqchip.spin import flip_statistics as fs

    rec = json.loads((ROOT / "results" / "verification" / "verification.json").read_text())["R4"]
    tr, pc = rec["trace"], rec["pipeline_channels"]
    lib, combo = library_and_combo(CASES["R4"])
    t, t1, t1p = tr["t_round"], tr["T1_e"], tr["T1_p"]
    t2p = lib.partners[combo.partner].T2_hahn.magnitude("s")
    shots = shots or {3: 40_000, 5: 30_000, 7: 20_000}
    out: dict[str, Any] = {}
    for label, f1, enc in (
        ("outer, f_rank1 0", 0.0, ds.OUTER),
        ("inner, f_rank1 0", 0.0, ds.INNER),
    ):
        own = fs.multiplet(t, ds.NC60Relaxation(t1, f1), enc)
        partner = fs.spin_one(t, t1p, t2p, pumped=True)
        nb = fs.lattice_dephasing(own, tr["J_c"], t)
        o, oth = fs.cross_dephasing(partner, tr["J_pe"], tr["r_pe_nm"], combo.pitch_nm, t)
        idle, split = fs.idle_channel(own, [o, nb, oth])
        ch = MemoryChannels(
            pc["depolarize1"],
            pc["depolarize2"],
            idle,
            0.0,
            pc["reset"],
            (split[0], split[1], split[2]),
        )
        model = FlipModel(
            combo.pitch_nm, tr["J_c"], t, own, own.own_pauli[2], partner, tr["J_pe"], tr["r_pe_nm"]
        )
        rows = []
        for d, n in shots.items():
            for lru in (True, False):
                r = sample_memory(
                    ch,
                    model,
                    d,
                    "x",
                    mode="correlated",
                    shots=n,
                    seed=101 + d,
                    leakage_reduction=lru,
                )
                rows.append(r)
                print(
                    f"  leakage {label} d={d} reduction={lru}: p_round {r['p_round']:.4f} "
                    f"leaked at end {r['leaked_data_fraction_at_end']:.3f}",
                    flush=True,
                )
        out[label] = {"leak_per_round": own.leak, "idle": idle, "rows": rows}
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    report: dict[str, Any] = {}
    print("1-2: reproduce R1-R5 and their screens", flush=True)
    report["reproduction"] = reproduce()
    print("3a: undemonstrated durations of R4", flush=True)
    report["durations_R4"] = durations()
    print(json.dumps(report["durations_R4"], indent=1), flush=True)
    print("3b: leakage reduction", flush=True)
    report["leakage_R4"] = leakage()
    (OUT / "phase0_audit.json").write_text(json.dumps(report, indent=1, default=str))
    print(f"wrote {OUT / 'phase0_audit.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
