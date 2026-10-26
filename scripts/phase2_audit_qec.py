"""Phase II no-go audit, items 5-6: leakage without ideal removal, and correlated readout shots,
for the 5 K N@C60 nuclear-memory island (PR #13 Stage-3 baseline, `scripts/arch_stage3.py`).

**Item 5: leakage** (alphaqchip.phase2.leakage).
- Leakage per CZ (Stage 2, field normal to the plane, mixed-isotope classes): 7.2e-5 at 4 nm
  and 1.9e-4 at 5 nm.
- Seepage from |+-3/2> back to the qubit levels: the escape rate of |3/2> at 5 K (1/0.227 s,
  from alphaqchip.phase2.en_memory with T1 = 0.34 s), giving 9.3e-4 per 0.21 ms round.
- LRU efficiency per round in {0, 0.01, 0.1, 0.5, 1}.
- Stationary start. The CZ depolarising part is reduced by the leakage now tracked
  explicitly, so nothing is double-counted.

**Item 6: correlated readout** (alphaqchip.phase2.readout_corr).
- Majority of m = 5-9 resonant shots.
- Intrinsic per-shot error 0.074 (NV T2 20 us) or 0.116 (2.5 us).
- NV ionisation 0-1e-2 per shot, with and without charge-resonance heralding.
- Molecular flip during the readout: t_read / 97 ms (the |1/2> escape time at 5 K).

Each readout error is then fed to the Stim memory (surface code, d = 3-7).

Output: docs/phase2/data/audit_qec.json.
"""

from __future__ import annotations

import json
import sys
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).parent))
import itertools

from arch_stage3 import island

from alphaqchip.arch.qec_sim import scan
from alphaqchip.phase2.leakage import LeakageParams, leaky_memory
from alphaqchip.phase2.readout_corr import majority_readout

OUT = Path("docs/phase2/data")
ROUND_S = 0.21e-3
SEEP = ROUND_S / 0.227  # escape from |3/2> at 5 K per round


def leakage_scan() -> list[dict[str, Any]]:
    base = island()
    rows = []
    for label, p_leak in (("4 nm", 7.2e-5), ("5 nm", 1.9e-4)):
        n = replace(base, p2_depol=max(0.0, base.p2_depol - p_leak / 0.8))
        for p_lru in (0.0, 0.01, 0.1, 0.5, 1.0):
            lk = LeakageParams(p_leak, SEEP, p_lru, stationary_start=True)
            pts = [leaky_memory(n, lk, d, d, shots=40_000 if d < 7 else 20_000, seed=11)
                   for d in (3, 5, 7)]
            lam = [a["per_round"] / b["per_round"] if b["per_round"] > 0 else None
                   for a, b in itertools.pairwise(pts)]
            rows.append({"spacing": label, "p_leak_per_CZ": p_leak, "p_seep_per_round": SEEP,
                         "p_lru": p_lru, "stationary_leaked_fraction":
                         pts[0]["stationary_leaked_fraction"],
                         "per_round": {p["d"]: p["per_round"] for p in pts},
                         "errors": {p["d"]: p["errors"] for p in pts},
                         "shots": {p["d"]: p["shots"] for p in pts}, "Lambda_ratio": lam})
            print(label, p_lru, [f"{p['per_round']:.2e}" for p in pts], lam, flush=True)
    return rows


def readout_scan() -> list[dict[str, Any]]:
    rows = []
    for p_shot, t_read in ((0.074, 0.206e-3), (0.116, 0.288e-3)):
        p_flip = t_read / 0.0971
        for m in (5, 7, 9):
            for q_ion in (0.0, 1e-4, 1e-3, 1e-2):
                for heralded in (False, True):
                    r = majority_readout(m, p_shot, q_ion, 0.0 if heralded else 0.05, p_flip,
                                         heralded, shots=400_000, seed=3)
                    r["t_read_s"] = t_read * m / (7 if p_shot > 0.1 else 5)
                    rows.append(r)
    return rows


def qec_with_readout(err: float, label: str) -> dict[str, Any]:
    n = replace(island(), p_meas=err, p_init=err)
    res = scan("surface", (3, 5, 7), n, max_shots=600_000, target_errors=400)
    return {"label": label, "p_meas": err, "per_round": {p["d"]: p["per_round"]
                                                         for p in res["points"]},
            "Lambda_ratio": res["Lambda"]}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    out: dict[str, Any] = {"leakage": leakage_scan(), "readout": readout_scan()}
    # readout errors that matter: independent (PR #13), ionisation 1e-3 unheralded / heralded
    pick = {}
    for r in out["readout"]:
        if r["p_shot"] == 0.074 and r["m"] == 5:
            pick[(r["q_ion"], r["heralded"])] = r["error"]
    out["qec_readout"] = [
        qec_with_readout(pick[(0.0, False)], "independent shots + molecular flip"),
        qec_with_readout(pick[(1e-3, False)], "ionisation 1e-3/shot, unheralded"),
        qec_with_readout(pick[(1e-3, True)], "ionisation 1e-3/shot, CR-heralded"),
        qec_with_readout(pick[(1e-2, False)], "ionisation 1e-2/shot, unheralded"),
    ]
    out["runtime_s"] = time.time() - t0
    (OUT / "audit_qec.json").write_text(json.dumps(out, indent=1, default=float))
    for q in out["qec_readout"]:
        print(q)


if __name__ == "__main__":
    main()
