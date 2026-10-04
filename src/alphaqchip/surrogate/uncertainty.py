"""Calibration diagnostics for surrogate uncertainty.

A surrogate's predicted spread is only useful if it is calibrated: about 68 %
of held-out labels should fall within ±1 predicted std. These metrics are
logged by the active-learning loop so that an over-confident surrogate is
visible before it steers a search.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]

_EPS = 1e-12


def z_scores(y: FloatArray, mean: FloatArray, std: FloatArray) -> FloatArray:
    return (np.asarray(y) - np.asarray(mean)) / np.maximum(np.asarray(std), _EPS)


def gaussian_nll(y: FloatArray, mean: FloatArray, std: FloatArray) -> float:
    s = np.maximum(np.asarray(std, dtype=float), _EPS)
    return float(
        np.mean(
            0.5 * np.log(2 * np.pi * s**2) + 0.5 * ((np.asarray(y) - np.asarray(mean)) / s) ** 2
        )
    )


def coverage(y: FloatArray, mean: FloatArray, std: FloatArray, n_sigma: float = 1.0) -> float:
    return float(np.mean(np.abs(z_scores(y, mean, std)) <= n_sigma))


def calibration_report(y: FloatArray, mean: FloatArray, std: FloatArray) -> dict[str, float]:
    y, mean = np.asarray(y, dtype=float), np.asarray(mean, dtype=float)
    return {
        "rmse": float(np.sqrt(np.mean((y - mean) ** 2))),
        "nll": gaussian_nll(y, mean, std),
        "coverage_1sigma": coverage(y, mean, std, 1.0),
        "coverage_2sigma": coverage(y, mean, std, 2.0),
        "mean_abs_z": float(np.mean(np.abs(z_scores(y, mean, std)))),
    }
