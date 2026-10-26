"""Phase II Task 5 check: a boundary-free logical error per round for the 5 K island.

**Why.** The metrics use R = d rounds for a distance-d memory, so eps per round contains the
boundary (initialisation and the final data readout) spread over d rounds. Here eps also comes
from the slope between R = d and R = 3d:

    eps = (1 - ((1 - 2 P(3d)) / (1 - 2 P(d)))^(1 / (2 d))) / 2

This cancels a common boundary factor A in 1 - 2 P(R) = A (1 - 2 eps)^R.

**Method.**
- The R = d counts are the baseline runs in qec_metrics.json (same model, same seeds); only
  R = 3d is sampled here.
- Intervals: a parametric bootstrap over both binomial counts (4000 draws, percentile 95 %).

Output: docs/phase2/data/rounds_slope.json.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from phase2_candidate_c import Island

from alphaqchip.phase2.leakage import leaky_memory

DATA = Path("docs/phase2/data")
SEED = 20261016
SHOTS_3D = {5: 50_000, 7: 32_000, 9: 16_000}
DRAWS = 4000


def slope_eps(p1: np.ndarray, p3: np.ndarray, d: int) -> np.ndarray:
    ratio = np.clip((1 - 2 * p3) / (1 - 2 * p1), 1e-12, None)
    return 0.5 * (1 - ratio ** (1 / (2 * d)))


def main() -> None:
    t0 = time.time()
    metrics = json.loads((DATA / "qec_metrics.json").read_text())
    runs_d = metrics["candidate_C_5K_island"]["baseline_d3_to_d9"]["runs"]
    n, lk = Island().channels()
    rng = np.random.default_rng(SEED)
    out: dict[str, Any] = {"seed": SEED, "shots_R3d": SHOTS_3D, "bootstrap_draws": DRAWS,
                           "distances": {}}
    draws = {}
    for d in (5, 7, 9):
        r1 = runs_d[str(d)]
        r3 = leaky_memory(n, lk, d, 3 * d, SHOTS_3D[d], seed=SEED + d)
        k1, n1, k3, n3 = r1["errors"], r1["shots"], r3["errors"], r3["shots"]
        eps = float(slope_eps(np.array(k1 / n1), np.array(k3 / n3), d))
        b1 = rng.binomial(n1, k1 / n1, DRAWS) / n1
        b3 = rng.binomial(n3, k3 / n3, DRAWS) / n3
        draws[d] = slope_eps(b1, b3, d)
        lo, hi = np.percentile(draws[d], [2.5, 97.5])
        out["distances"][str(d)] = {
            "R_d": {"errors": k1, "shots": n1, "per_round": r1["per_round"]},
            "R_3d": {"errors": k3, "shots": n3, "per_round": r3["per_round"]},
            "eps_slope": eps, "eps_slope_ci95": [float(lo), float(hi)],
            "boundary_share_of_R_d_estimate": 1 - eps / r1["per_round"],
        }
        print(f"d={d}: R=d {r1['per_round']:.3e}, R=3d {r3['per_round']:.3e}, slope "
              f"{eps:.3e} [{lo:.3e}, {hi:.3e}]", flush=True)
    lam: dict[str, Any] = {}
    for a, b in ((5, 7), (7, 9)):
        ratio = draws[a] / draws[b]
        point = (out["distances"][str(a)]["eps_slope"] / out["distances"][str(b)]["eps_slope"])
        lo, hi = np.percentile(ratio, [2.5, 97.5])
        lam[f"{a}->{b}"] = {"Lambda": point, "ci95": [float(lo), float(hi)]}
        print(f"Lambda {a}->{b} (slope): {point:.2f} [{lo:.2f}, {hi:.2f}]", flush=True)
    out["Lambda_slope"] = lam
    out["runtime_s"] = time.time() - t0
    (DATA / "rounds_slope.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
