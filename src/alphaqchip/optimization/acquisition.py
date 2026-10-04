"""Acquisition functions (higher score = more attractive to evaluate next).

Conventions: surrogate targets are minimised; ``mean``/``std`` are the
ensemble mean and standard deviation of the prediction.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import Literal

import numpy as np
import numpy.typing as npt
from scipy.stats import norm

FloatArray = npt.NDArray[np.float64]

AcquisitionName = Literal["random", "uncertainty", "lcb", "ei", "ehvi"]


def random_scores(n: int, rng: np.random.Generator) -> FloatArray:
    return rng.uniform(size=n)


def uncertainty_scores(std: FloatArray) -> FloatArray:
    """Pure exploration: largest ensemble disagreement first."""
    return np.asarray(std, dtype=float)


def lower_confidence_bound(mean: FloatArray, std: FloatArray, kappa: float = 2.0) -> FloatArray:
    return -(np.asarray(mean) - kappa * np.asarray(std))


def expected_improvement(
    mean: FloatArray, std: FloatArray, best: float, xi: float = 0.0
) -> FloatArray:
    """Analytic EI for minimisation under a Gaussian predictive distribution."""
    mean, std = np.asarray(mean, dtype=float), np.asarray(std, dtype=float)
    improvement = best - mean - xi
    with np.errstate(divide="ignore", invalid="ignore"):
        z = np.where(std > 0, improvement / std, 0.0)
    ei = improvement * norm.cdf(z) + std * norm.pdf(z)
    return np.where(std > 0, ei, np.maximum(improvement, 0.0))


def expected_hypervolume_improvement(*_: object, **__: object) -> FloatArray:
    """Placeholder for multi-objective EHVI (planned; use scalarised EI meanwhile)."""
    raise NotImplementedError(
        "EHVI is not implemented; use acquisition='ei' with random scalarisation"
    )


def score(
    name: AcquisitionName,
    mean: FloatArray,
    std: FloatArray,
    *,
    rng: np.random.Generator,
    best: float | None = None,
    kappa: float = 2.0,
    xi: float = 0.0,
) -> FloatArray:
    if name == "random":
        return random_scores(len(mean), rng)
    if name == "uncertainty":
        return uncertainty_scores(std)
    if name == "lcb":
        return lower_confidence_bound(mean, std, kappa)
    if name == "ei":
        if best is None:
            raise ValueError("expected improvement needs the best observed value")
        return expected_improvement(mean, std, best, xi)
    return expected_hypervolume_improvement(mean, std)


def select_top(scores: FloatArray, k: int, rng: np.random.Generator) -> list[int]:
    """Indices of the k highest scores; ties broken randomly."""
    jitter = rng.uniform(0, 1e-12, size=len(scores))
    return [int(i) for i in np.argsort(-(np.asarray(scores) + jitter))[:k]]


ScoreFunction = Callable[..., FloatArray]
