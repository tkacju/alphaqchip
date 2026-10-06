"""Readout statistics for photon-counting (threshold) readout.

The spin state is inferred by counting photons and comparing with an integer
threshold k: "bright" if n >= k. With Poisson counts of means lambda_b and
lambda_d (bright, dark)::

    e_bright = P(n < k | lambda_b),  e_dark = P(n >= k | lambda_d)
    error    = min_k (e_bright + e_dark) / 2

Repetitive (e.g. nuclear-assisted) readout with N ideal QND repetitions sums
the counts, i.e. replaces lambda by N * lambda. The idealisation (no spin flips
during readout, no extra noise) is an upper bound on achievable fidelity.
At room temperature, typical single-shot photon numbers of spin defects are far
below one, which is why single-shot readout is hard there.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt
from scipy.special import pdtr, pdtrc
from scipy.stats import poisson

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


@dataclass(frozen=True)
class ReadoutStatistics:
    threshold: int
    error_bright: float
    error_dark: float

    @property
    def error(self) -> float:
        return 0.5 * (self.error_bright + self.error_dark)

    @property
    def fidelity(self) -> float:
        return 1.0 - self.error


def poisson_threshold_readout(mean_bright: float, mean_dark: float) -> ReadoutStatistics:
    """Optimal-threshold readout statistics for scalar Poisson means."""
    if mean_bright <= mean_dark:
        return ReadoutStatistics(threshold=0, error_bright=0.0, error_dark=1.0)
    k_max = int(np.ceil(mean_bright + 10.0 * np.sqrt(mean_bright) + 10.0))
    k = np.arange(1, k_max + 1)
    e_b = poisson.cdf(k - 1, mean_bright)
    e_d = poisson.sf(k - 1, mean_dark)
    best = int(np.argmin(e_b + e_d))
    return ReadoutStatistics(
        threshold=int(k[best]), error_bright=float(e_b[best]), error_dark=float(e_d[best])
    )


def optimal_threshold(mean_bright: ArrayLike, mean_dark: ArrayLike) -> FloatArray:
    """Integer threshold k ("bright" if n >= k) minimising e_bright + e_dark.

    Raising the threshold from k to k + 1 changes the error sum by
    P(n = k | lambda_b) - P(n = k | lambda_d), negative while
    k < x* = (lambda_b - lambda_d) / ln(lambda_b / lambda_d) (the likelihood-ratio
    crossing, i.e. the maximum-likelihood rule). Hence k = max(1, ceil(x*)).
    Requires lambda_b > lambda_d >= 0.
    """
    lam_b, lam_d = np.asarray(mean_bright, dtype=float), np.asarray(mean_dark, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        crossing = (lam_b - lam_d) / (np.log(lam_b) - np.log(lam_d))
    return np.maximum(1.0, np.ceil(np.nan_to_num(crossing, nan=1.0)))


def poisson_threshold_error(mean_bright: ArrayLike, mean_dark: ArrayLike) -> FloatArray:
    """Vectorised optimal-threshold assignment error (average of the two errors)."""
    lam_b = np.atleast_1d(np.asarray(mean_bright, dtype=float))
    lam_d = np.atleast_1d(np.asarray(mean_dark, dtype=float))
    lam_b, lam_d = np.broadcast_arrays(lam_b, lam_d)
    no_contrast = lam_b <= lam_d
    k = optimal_threshold(np.where(no_contrast, 2.0, lam_b), np.where(no_contrast, 1.0, lam_d))
    best = 0.5 * (pdtr(k - 1, lam_b) + pdtrc(k - 1, lam_d))  # P(n<k|b), P(n>=k|d)
    best = np.where(no_contrast, 0.5, best)
    return best.reshape(
        np.shape(np.asarray(mean_bright, dtype=float) + np.asarray(mean_dark, dtype=float))
    )


def repetitive_readout_error(
    mean_bright_per_shot: ArrayLike, mean_dark_per_shot: ArrayLike, repetitions: int
) -> FloatArray:
    """Assignment error of N ideal QND repetitions (counts summed)."""
    if repetitions < 1:
        raise ValueError("repetitions must be >= 1")
    return poisson_threshold_error(
        np.asarray(mean_bright_per_shot, dtype=float) * repetitions,
        np.asarray(mean_dark_per_shot, dtype=float) * repetitions,
    )
