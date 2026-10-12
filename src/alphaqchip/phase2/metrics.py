"""QEC metrics, defined and reported separately (Phase II Task 5).

**Definitions** (never conflated):
1. **Physical error for a matched task and time,** p_phys(t): the error of the best
   demonstrated physical memory in the same device (or platform) stored for the same elapsed
   time t as one QEC cycle. Pure dephasing p(t) = (1 - exp(-t/T)) / 2 unless the baseline
   says otherwise.
2. **Logical error per complete QEC cycle,** eps_L(d): from the memory experiment, converted
   per round as eps = (1 - (1 - 2 P)^(1/R)) / 2.
3. **Logical error per matched elapsed time,** eps_L(d) for the same window t, and the rate
   eps_L / t_cycle.
4. **Suppression ratio** Lambda_d = eps_L(d) / eps_L(d + 2), with its uncertainty from the
   error counts. This is NOT the threshold scale p_th / p_eff, which only predicts Lambda under
   a fitted scaling law; the two are reported separately.
5. **Statistical uncertainty:** Wilson intervals on the counts. The effective sample size is
   the number of independent shots (every simulator here samples independent shots; no
   importance weights).
6. **Leakage and correlated faults:** the stationary leaked fraction, and the correlated-fault
   share of the error from an ablation (the same model with the correlated mechanism removed).
7. **Genuine break-even:** eps_L(d) per cycle below p_phys over the same elapsed time, against
   the best demonstrated physical memory. Beating a weaker memory is reported, but not as
   break-even.
8. **Predicted below-threshold scaling:** a fit eps_L(d) = C Lambda^(-(d+1)/2) over the
   simulated distances d >= 5 (d = 3 is pre-asymptotic and is used only when fewer than two
   larger distances exist), extrapolated to the distance needed for break-even and for 1e-6
   per cycle. A prediction, never a demonstration.

A passing test suite establishes implementation consistency, not physical validity.
"""

from __future__ import annotations

import itertools
import math
from typing import Any


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return 0.0, 1.0
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def per_round(p_shot: float, rounds: int) -> float:
    if p_shot >= 0.5:
        return 0.5
    return 0.5 * (1.0 - (1.0 - 2.0 * p_shot) ** (1.0 / rounds))


def ratio_ci(k1: int, n1: int, r1: int, k2: int, n2: int, r2: int, z: float = 1.96
             ) -> dict[str, float]:
    """Lambda = eps(d) / eps(d + 2) with a delta-method interval on log(eps), with
    var(log p) ~ (1 - p) / k for binomial counts (the per-round conversion is nearly linear
    at small p)."""
    e1, e2 = per_round(k1 / n1, r1), per_round(k2 / n2, r2)
    if k1 == 0 or k2 == 0 or e2 == 0:
        return {"Lambda": math.inf if e2 == 0 else 0.0, "lo": 0.0, "hi": math.inf}
    lam = e1 / e2
    s = math.sqrt((1 - k1 / n1) / k1 + (1 - k2 / n2) / k2)
    return {"Lambda": lam, "lo": lam * math.exp(-z * s), "hi": lam * math.exp(z * s)}


def dephasing_memory(t: float, t_mem: float) -> float:
    return 0.5 * (1.0 - math.exp(-t / t_mem))


def scaling_fit(points: dict[int, float]) -> dict[str, float]:
    """Least squares of log eps = log C - ((d+1)/2) log Lambda over the given distances."""
    ds = sorted(points)
    if len(ds) < 2:
        return {}
    xs = [(d + 1) / 2 for d in ds]
    ys = [math.log(points[d]) for d in ds]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys, strict=True)) / sxx
    lam = math.exp(-slope)
    c = math.exp(my - slope * mx)
    return {"C": c, "Lambda_fit": lam}


def distance_for(target: float, fit: dict[str, float]) -> float:
    """Smallest odd d with C Lambda^(-(d+1)/2) <= target (inf if Lambda <= 1)."""
    if not fit or fit["Lambda_fit"] <= 1.0:
        return math.inf
    d = 1
    while fit["C"] * fit["Lambda_fit"] ** (-(d + 1) / 2) > target and d < 999:
        d += 2
    return float(d)


def report(eps_by_d: dict[int, float], t_cycle: float, p_phys: float,
           counts: dict[int, tuple[int, int, int]] | None = None, leak_fraction: float = 0.0,
           correlated_share: float | None = None) -> dict[str, Any]:
    """Assemble the eight quantities for one design (per-round eps by distance)."""
    out: dict[str, Any] = {
        "1_physical_error_matched_time": p_phys,
        "2_logical_error_per_cycle": eps_by_d,
        "3_logical_error_rate_per_s": {d: e / t_cycle for d, e in eps_by_d.items()},
        "t_cycle_s": t_cycle,
        "6_stationary_leaked_fraction": leak_fraction,
        "6_correlated_fault_share": correlated_share,
    }
    ds = sorted(eps_by_d)
    lam = {}
    for a, b in itertools.pairwise(ds):
        if counts and a in counts and b in counts:
            k1, n1, r1 = counts[a]
            k2, n2, r2 = counts[b]
            lam[f"{a}->{b}"] = ratio_ci(k1, n1, r1, k2, n2, r2)
        else:
            lam[f"{a}->{b}"] = {"Lambda": eps_by_d[a] / eps_by_d[b] if eps_by_d[b] else math.inf}
    out["4_suppression_ratio"] = lam
    if counts:
        out["5_statistics"] = {d: {"errors": c[0], "shots": c[1], "rounds": c[2],
                                   "effective_sample_size": c[1],
                                   "ci95_per_round": [per_round(x, c[2])
                                                      for x in wilson(c[0], c[1])]}
                               for d, c in counts.items()}
    best_d = min(eps_by_d, key=lambda d: eps_by_d[d]) if eps_by_d else None
    best = eps_by_d[best_d] if best_d is not None else math.inf
    upper = best
    if counts and best_d in counts:
        k, n, r = counts[best_d]
        upper = per_round(wilson(k, n)[1], r)
    out["7_break_even"] = {"best_distance": best_d, "best_logical_per_cycle": best,
                           "best_logical_upper95": upper, "physical_same_time": p_phys,
                           "achieved": best < p_phys, "achieved_at_95": upper < p_phys}
    fit_ds = [d for d in ds if d >= 5]
    if len(fit_ds) < 2:
        fit_ds = ds
    fit = scaling_fit({d: eps_by_d[d] for d in fit_ds})
    out["8_predicted_scaling"] = {**fit, "fitted_distances": fit_ds,
                                  "d_for_break_even": distance_for(p_phys, fit),
                                  "d_for_1e-6": distance_for(1e-6, fit),
                                  "status": "prediction from a fit, not a demonstration"}
    return out
