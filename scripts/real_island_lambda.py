#!/usr/bin/env python
"""Island Lambda (5->7) at the swap errors from the pulse-level simulation
(``scripts/real_island_swap.py``), with the Gate 0 requirement-scan sampler unchanged
(``scripts/gate0_fullerene_gate.py`` part C: Phase IV periodic sampler, Protocol A, design b,
repair every 2 rounds, 40k / 24k shots, T2n = 0.1 s).

    PYTHONPATH=src python scripts/real_island_lambda.py --workers 4
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

OUT = Path("results/real_physics/island_swap")


def main() -> None:
    from gate0_fullerene_gate import scan_point

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    scan = json.loads((OUT / "scan_rwa_B0_0.15.json").read_text())["rows"]
    trk = json.loads((OUT / "tracking_points.json").read_text())

    def pick(iso: str, pol: str, b1: float) -> float:
        r = next(x for x in scan if x["isotope"] == iso and x["polarization"] == pol
                 and abs(x["B1_mT"] - b1) < 1e-9)
        return float(r["error_markov_T2_plus_quasistatic"])

    points = [
        ("15N, circular rf 6 mT, island noise (H1)", pick("15N", "circular", 6.0)),
        ("15N, circular rf 10 mT, island noise (H1)", pick("15N", "circular", 10.0)),
        ("15N, circular rf 6 mT, 3x slow-bath tracking", trk[0]["error"]),
    ]
    t0 = time.time()
    jobs = [(err, 0.1, args.quick, 20261018 + 31 * i) for i, (_, err) in enumerate(points)]
    with ProcessPoolExecutor(args.workers) as ex:
        rows = list(ex.map(scan_point, jobs))
    out = []
    for (label, err), r in zip(points, rows, strict=True):
        lam = r["Lambda_5_7"]
        out.append({"label": label, "swap_error": err, "t2n_s": 0.1, "Lambda_5_7": lam,
                    "eps7_over_matched": r["eps7_over_matched"], "per_round": r["per_round"]})
        print(f"{label:48s} swap {err:.2e}: Lambda {lam['Lambda']:.2f} [{lam['lo']:.2f}, "
              f"{lam['hi']:.2f}], eps7/matched {r['eps7_over_matched']:.2f}", flush=True)
    (OUT / "island_lambda_at_simulated_swap.json").write_text(json.dumps(
        {"rows": out, "seconds": time.time() - t0, "sampler": "gate0_fullerene_gate.scan_point",
         "shots": "10k/6k (quick)" if args.quick else "40k/24k"}, indent=1, default=float))


if __name__ == "__main__":
    main()
