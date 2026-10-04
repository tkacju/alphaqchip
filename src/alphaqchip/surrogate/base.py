"""Regressor protocol and light-weight numpy regressors.

:class:`RandomFourierRidge` approximates an RBF-kernel ridge regression with
random Fourier features (Rahimi & Recht, 2007). It is a deliberately simple
baseline: fast, dependency-free and good enough to drive acquisition on small
toy datasets. Graph neural networks (PyG) can implement the same protocol.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]


@runtime_checkable
class Regressor(Protocol):
    def fit(self, X: FloatArray, y: FloatArray) -> Regressor: ...

    def predict(self, X: FloatArray) -> FloatArray: ...


class _Standardizer:
    def __init__(self) -> None:
        self.mean: FloatArray | None = None
        self.scale: FloatArray | None = None

    def fit(self, X: FloatArray) -> _Standardizer:
        self.mean = X.mean(axis=0)
        scale = X.std(axis=0)
        self.scale = np.where(scale > 0, scale, 1.0)
        return self

    def transform(self, X: FloatArray) -> FloatArray:
        assert self.mean is not None, "fit first"
        assert self.scale is not None, "fit first"
        return (X - self.mean) / self.scale


class LinearRidge:
    def __init__(self, alpha: float = 1e-3) -> None:
        self.alpha = alpha
        self._std = _Standardizer()
        self._w: FloatArray | None = None
        self._b = 0.0

    def fit(self, X: FloatArray, y: FloatArray) -> LinearRidge:
        X, y = np.asarray(X, dtype=float), np.asarray(y, dtype=float)
        Z = self._std.fit(X).transform(X)
        self._b = float(y.mean())
        A = Z.T @ Z + self.alpha * np.eye(Z.shape[1])
        self._w = np.linalg.solve(A, Z.T @ (y - self._b))
        return self

    def predict(self, X: FloatArray) -> FloatArray:
        assert self._w is not None, "fit first"
        return self._std.transform(np.asarray(X, dtype=float)) @ self._w + self._b


class RandomFourierRidge:
    def __init__(
        self,
        n_features: int = 256,
        lengthscale: float | None = None,
        alpha: float = 1e-3,
        seed: int = 0,
    ) -> None:
        self.n_features = n_features
        self.lengthscale = lengthscale
        self.alpha = alpha
        self.seed = seed
        self._std = _Standardizer()
        self._W: FloatArray | None = None
        self._b: FloatArray | None = None
        self._coef: FloatArray | None = None
        self._y_mean = 0.0

    def _features(self, Z: FloatArray) -> FloatArray:
        assert self._W is not None
        assert self._b is not None
        return np.sqrt(2.0 / self.n_features) * np.cos(Z @ self._W + self._b)

    @staticmethod
    def _median_heuristic(Z: FloatArray, rng: np.random.Generator) -> float:
        idx = rng.choice(Z.shape[0], size=min(Z.shape[0], 200), replace=False)
        sub = Z[idx]
        d = np.sqrt(((sub[:, None, :] - sub[None, :, :]) ** 2).sum(-1))
        positive = d[d > 0]
        return float(np.median(positive)) if positive.size else 1.0

    def fit(self, X: FloatArray, y: FloatArray) -> RandomFourierRidge:
        X, y = np.asarray(X, dtype=float), np.asarray(y, dtype=float)
        rng = np.random.default_rng(self.seed)
        Z = self._std.fit(X).transform(X)
        ell = self.lengthscale or self._median_heuristic(Z, rng)
        self._W = rng.normal(0.0, 1.0 / ell, size=(Z.shape[1], self.n_features))
        self._b = rng.uniform(0.0, 2 * np.pi, size=self.n_features)
        phi = self._features(Z)
        self._y_mean = float(y.mean())
        A = phi.T @ phi + self.alpha * np.eye(self.n_features)
        self._coef = np.linalg.solve(A, phi.T @ (y - self._y_mean))
        return self

    def predict(self, X: FloatArray) -> FloatArray:
        assert self._coef is not None, "fit first"
        phi = self._features(self._std.transform(np.asarray(X, dtype=float)))
        return phi @ self._coef + self._y_mean
