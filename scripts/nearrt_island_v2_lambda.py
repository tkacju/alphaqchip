#!/usr/bin/env python
"""Island v2: Lambda (5->7) at the echo-protected 15N swap errors (Gate 0 sampler unchanged:
Phase IV periodic sampler, Protocol A, design b, repair every 2 rounds, T2n 0.1 s, 40k/24k
shots).

    PYTHONPATH=src python scripts/nearrt_island_v2_lambda.py --workers 2
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

OUT = Path("results/near_rt")


def main() -> None:
    from gate0_fullerene_gate import scan_point

    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    echo = json.loads(Path("results/real_physics/island_swap/echo_swap.json").read_text())

    def pick(pol: str, b1_mt: float) -> float:
        return float(next(r["error"] for r in echo if r["isotope"] == "15N"
                          and r["polarization"] == pol and abs(r["B1_mT"] - b1_mt) < 1e-6))

    points = [("15N, echo swap, circular rf 6 mT", pick("circular", 6.0)),
              ("15N, echo swap, linear rf 6 mT", pick("linear", 6.0))]
    t0 = time.time()
    jobs = [(err, 0.1, False, 20261019 + 31 * i) for i, (_, err) in enumerate(points)]
    with ProcessPoolExecutor(args.workers) as ex:
        rows = list(ex.map(scan_point, jobs))
    out = []
    for (label, err), r in zip(points, rows, strict=True):
        lam = r["Lambda_5_7"]
        out.append({"label": label, "swap_error": err, "Lambda_5_7": lam,
                    "eps7_over_matched": r["eps7_over_matched"]})
        print(f"{label}: swap {err:.2e} Lambda {lam['Lambda']:.2f} [{lam['lo']:.2f}, "
              f"{lam['hi']:.2f}] eps7/matched {r['eps7_over_matched']:.2f}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "island_v2_lambda.json").write_text(json.dumps({"rows": out,
                                                           "seconds": time.time() - t0},
                                                          indent=1, default=float))


if __name__ == "__main__":
    main()
