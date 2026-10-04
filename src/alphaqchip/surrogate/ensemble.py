"""Bootstrap ensembles: epistemic uncertainty from member disagreement."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import numpy.typing as npt

from alphaqchip.surrogate.base import RandomFourierRidge, Regressor

FloatArray = npt.NDArray[np.float64]

RegressorFactory = Callable[[int], Regressor]


def default_factory(seed: int) -> Regressor:
    return RandomFourierRidge(n_features=128, alpha=1e-2, seed=seed)


class BootstrapEnsemble:
    def __init__(
        self, factory: RegressorFactory = default_factory, n_members: int = 8, seed: int = 0
    ) -> None:
        if n_members < 2:
            raise ValueError("an ensemble needs at least two members")
        self.factory = factory
        self.n_members = n_members
        self.seed = seed
        self.members: list[Regressor] = []

    def fit(self, X: FloatArray, y: FloatArray) -> BootstrapEnsemble:
        X, y = np.asarray(X, dtype=float), np.asarray(y, dtype=float)
        rng = np.random.default_rng(self.seed)
        n = X.shape[0]
        self.members = []
        for k in range(self.n_members):
            idx = rng.integers(0, n, size=n)
            member = self.factory(self.seed * 1000 + k)
            member.fit(X[idx], y[idx])
            self.members.append(member)
        return self

    def predict_members(self, X: FloatArray) -> FloatArray:
        if not self.members:
            raise RuntimeError("fit the ensemble first")
        return np.stack([m.predict(X) for m in self.members])

    def predict(self, X: FloatArray) -> tuple[FloatArray, FloatArray]:
        """(mean, std) over members; std is the ensemble (epistemic) spread."""
        preds = self.predict_members(X)
        return preds.mean(axis=0), preds.std(axis=0, ddof=1)
