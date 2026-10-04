"""Pool-based multi-objective Bayesian optimisation (ParEGO-style scalarisation).

Each iteration:

1. fit one bootstrap ensemble per objective on the evaluated archive
   (normalised minimisation-space targets; infeasible points penalised);
2. draw a random weight vector and form an augmented Chebyshev scalarisation
   per ensemble member, giving a predictive mean/std of the scalarised value;
3. score a random candidate pool with an acquisition function and evaluate
   the top batch with the (expensive) evaluator.

The same machinery serves active learning; only the label differs.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import numpy.typing as npt

from alphaqchip.optimization.acquisition import AcquisitionName, score, select_top
from alphaqchip.optimization.evolutionary import EvaluatedPoint, EvaluateFn
from alphaqchip.optimization.search_space import SearchSpace
from alphaqchip.surrogate.ensemble import BootstrapEnsemble, RegressorFactory, default_factory

FloatArray = npt.NDArray[np.float64]

IterationCallback = Callable[[int, list[EvaluatedPoint], dict[str, float]], None]


def chebyshev(values: FloatArray, weights: FloatArray, rho: float = 0.05) -> FloatArray:
    """Augmented Chebyshev scalarisation over the last axis (minimisation)."""
    weighted = values * weights
    return np.max(weighted, axis=-1) + rho * np.sum(weighted, axis=-1)


def finite_targets(F: FloatArray, violation: FloatArray, penalty: float = 1.0) -> FloatArray:
    """Replace non-finite objective values by (column max + 1) and add a violation penalty."""
    F = np.array(F, dtype=float)
    for k in range(F.shape[1]):
        col = F[:, k]
        finite = col[np.isfinite(col)]
        fill = (float(np.max(finite)) + 1.0) if finite.size else 1.0
        F[~np.isfinite(col), k] = fill
    return F + penalty * np.asarray(violation, dtype=float)[:, None]


class PoolMOBO:
    def __init__(
        self,
        space: SearchSpace,
        evaluate: EvaluateFn,
        *,
        rng: np.random.Generator,
        acquisition: AcquisitionName = "ei",
        pool_size: int = 512,
        batch_size: int = 8,
        n_initial: int = 16,
        n_members: int = 8,
        factory: RegressorFactory = default_factory,
        on_iteration: IterationCallback | None = None,
    ) -> None:
        self.space = space
        self._evaluate = evaluate
        self.rng = rng
        self.acquisition: AcquisitionName = acquisition
        self.pool_size = pool_size
        self.batch_size = batch_size
        self.n_initial = n_initial
        self.n_members = n_members
        self.factory = factory
        self.on_iteration = on_iteration
        self.archive: list[EvaluatedPoint] = []
        self._seen: set[str] = set()

    def _add(self, points: list[EvaluatedPoint]) -> None:
        for p in points:
            if p.genome.key not in self._seen:
                self._seen.add(p.genome.key)
                self.archive.append(p)

    def _fit_predict(self, pool_X: FloatArray) -> tuple[FloatArray, FloatArray]:
        X = np.stack([self.space.encode(p.genome) for p in self.archive])
        F = finite_targets(
            np.stack([p.F for p in self.archive]), np.array([p.violation for p in self.archive])
        )
        lo, hi = F.min(axis=0), F.max(axis=0)
        span = np.where(hi > lo, hi - lo, 1.0)
        Y = (F - lo) / span
        member_preds = []
        for k in range(Y.shape[1]):
            ens = BootstrapEnsemble(
                self.factory, self.n_members, seed=int(self.rng.integers(2**31))
            )
            member_preds.append(ens.fit(X, Y[:, k]).predict_members(pool_X))
        return np.stack(member_preds, axis=-1), Y  # (members, pool, m), observed normalised

    def run(self, iterations: int) -> list[EvaluatedPoint]:
        initial = [self.space.sample(self.rng) for _ in range(self.n_initial)]
        self._add(self._evaluate(initial, 0))
        for it in range(1, iterations + 1):
            pool = [
                g
                for g in (self.space.sample(self.rng) for _ in range(self.pool_size))
                if g.key not in self._seen
            ]
            if not pool:
                break
            pool_X = np.stack([self.space.encode(g) for g in pool])
            preds, observed = self._fit_predict(pool_X)
            weights = self.rng.dirichlet(np.ones(preds.shape[-1]))
            scal = chebyshev(preds, weights)  # (members, pool)
            mean, std = scal.mean(axis=0), scal.std(axis=0, ddof=1)
            best = float(np.min(chebyshev(observed, weights)))
            scores = score(self.acquisition, mean, std, rng=self.rng, best=best)
            chosen = [pool[i] for i in select_top(scores, self.batch_size, self.rng)]
            self._add(self._evaluate(chosen, it))
            if self.on_iteration is not None:
                self.on_iteration(
                    it, self.archive, {"best_scalarised": best, "mean_pred_std": float(std.mean())}
                )
        return self.archive
