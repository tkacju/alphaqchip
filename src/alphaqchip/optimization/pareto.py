"""Pareto analysis in minimisation space (see :mod:`alphaqchip.optimization.objectives`).

* fast non-dominated sorting and crowding distance (Deb et al., NSGA-II, 2002)
* constrained domination: feasible beats infeasible; among infeasible, lower
  total violation wins
* exact 2-D hypervolume, Monte Carlo hypervolume for more objectives
* probabilistic Pareto membership: the fraction of joint Monte Carlo draws in
  which a candidate is non-dominated. With inputs uncertain by orders of
  magnitude, this is more honest than a front computed on medians.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]
BoolArray = npt.NDArray[np.bool_]


def dominates(a: FloatArray, b: FloatArray) -> bool:
    """True if ``a`` Pareto-dominates ``b`` (minimisation)."""
    return bool(np.all(a <= b) and np.any(a < b))


def _domination_matrix(F: FloatArray) -> BoolArray:
    le = np.all(F[:, None, :] <= F[None, :, :], axis=2)
    lt = np.any(F[:, None, :] < F[None, :, :], axis=2)
    return le & lt  # [i, j]: i dominates j


def non_dominated_sort(F: FloatArray) -> list[list[int]]:
    """Fronts as lists of row indices; front 0 is the Pareto front."""
    F = np.asarray(F, dtype=float)
    n = F.shape[0]
    if n == 0:
        return []
    dom = _domination_matrix(F)
    dominated_count = dom.sum(axis=0)
    fronts: list[list[int]] = []
    current = [i for i in range(n) if dominated_count[i] == 0]
    remaining = dominated_count.copy()
    while current:
        fronts.append(current)
        nxt = []
        for i in current:
            for j in np.nonzero(dom[i])[0]:
                remaining[j] -= 1
                if remaining[j] == 0:
                    nxt.append(int(j))
        current = sorted(nxt)
    return fronts


def pareto_mask(F: FloatArray) -> BoolArray:
    mask = np.zeros(np.asarray(F).shape[0], dtype=bool)
    fronts = non_dominated_sort(F)
    if fronts:
        mask[fronts[0]] = True
    return mask


def pareto_ranks(F: FloatArray) -> npt.NDArray[np.int64]:
    ranks = np.full(np.asarray(F).shape[0], -1, dtype=np.int64)
    for r, front in enumerate(non_dominated_sort(F)):
        ranks[front] = r
    return ranks


def constrained_ranks(F: FloatArray, violation: FloatArray) -> npt.NDArray[np.int64]:
    """Deb's constrained ranking: feasible fronts first, then infeasible by violation."""
    F, violation = np.asarray(F, dtype=float), np.asarray(violation, dtype=float)
    ranks = np.full(F.shape[0], -1, dtype=np.int64)
    feasible = np.nonzero(violation <= 0)[0]
    next_rank = 0
    if feasible.size:
        for front in non_dominated_sort(F[feasible]):
            ranks[feasible[front]] = next_rank
            next_rank += 1
    infeasible = np.nonzero(violation > 0)[0]
    for v in np.unique(violation[infeasible]):
        ranks[infeasible[violation[infeasible] == v]] = next_rank
        next_rank += 1
    return ranks


def crowding_distance(F: FloatArray) -> FloatArray:
    F = np.asarray(F, dtype=float)
    n, m = F.shape
    dist = np.zeros(n)
    if n <= 2:
        return np.full(n, np.inf)
    for k in range(m):
        order = np.argsort(F[:, k], kind="stable")
        col = F[order, k]
        dist[order[0]] = dist[order[-1]] = np.inf
        span = col[-1] - col[0]
        if not np.isfinite(span) or span <= 0:
            continue
        dist[order[1:-1]] += (col[2:] - col[:-2]) / span
    return dist


def hypervolume_2d(F: FloatArray, reference: FloatArray) -> float:
    """Exact dominated hypervolume of a 2-objective set w.r.t. a reference point."""
    F = np.asarray(F, dtype=float)
    ref = np.asarray(reference, dtype=float)
    pts = F[np.all(ref > F, axis=1)]
    if pts.size == 0:
        return 0.0
    pts = pts[pareto_mask(pts)]
    pts = pts[np.argsort(pts[:, 0])]
    volume, prev_y = 0.0, ref[1]
    for x, y in pts:
        volume += (ref[0] - x) * (prev_y - y)
        prev_y = y
    return float(volume)


def hypervolume_mc(F: FloatArray, reference: FloatArray, n: int = 100_000, seed: int = 0) -> float:
    """Monte Carlo hypervolume estimate for any number of objectives."""
    F = np.asarray(F, dtype=float)
    ref = np.asarray(reference, dtype=float)
    pts = F[np.all(ref > F, axis=1)]
    if pts.size == 0:
        return 0.0
    lower = pts.min(axis=0)
    rng = np.random.default_rng(seed)
    draws = rng.uniform(lower, ref, size=(n, F.shape[1]))
    dominated = np.zeros(n, dtype=bool)
    for p in pts:
        dominated |= np.all(draws >= p, axis=1)
    return float(np.prod(ref - lower) * dominated.mean())


def pareto_membership_probability(
    samples: FloatArray, feasible: BoolArray | None = None
) -> FloatArray:
    """P(non-dominated) per candidate from joint samples of shape (n_cand, n_draws, n_obj).

    ``feasible`` restricts the competition to feasible candidates; infeasible
    ones get probability 0.
    """
    samples = np.asarray(samples, dtype=float)
    n_cand, n_draws, _ = samples.shape
    pool = np.ones(n_cand, dtype=bool) if feasible is None else np.asarray(feasible, dtype=bool)
    counts = np.zeros(n_cand)
    idx = np.nonzero(pool)[0]
    if idx.size == 0:
        return counts
    for s in range(n_draws):
        counts[idx] += pareto_mask(samples[idx, s, :])
    return counts / n_draws
