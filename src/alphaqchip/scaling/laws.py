"""Empirical scaling-law classification.

A quantity q(N) is evaluated on a dense log-spaced grid of sizes and compared,
in log space, with one-parameter forms ``c * f(N)``. The form with the
smallest root-mean-square log residual wins; a simpler form (earlier in
:data:`LAW_FORMS`) is preferred when its residual is within ``tolerance`` of
the best. Exponential growth or decay (ln q linear in N) is tested
separately. Only the upper part of the grid is used, because the asymptotic
class is what decides whether an architecture scales (small arrays are often
dominated by fixed costs or a single partly filled tile).

The tail exponent ``d ln q / d ln N`` over the largest sizes is always
reported next to the label, so a classification can be checked against the
raw local slope.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]


def _log1p(n: FloatArray) -> FloatArray:
    return np.log(n + 1.0)


LAW_FORMS: tuple[tuple[str, Callable[[FloatArray], FloatArray]], ...] = (
    ("O(1)", np.ones_like),
    ("O(log N)", _log1p),
    ("O(sqrt N)", np.sqrt),
    ("O(N)", lambda n: n),
    ("O(N log N)", lambda n: n * _log1p(n)),
    ("O(N log^2 N)", lambda n: n * _log1p(n) ** 2),
    ("O(N^1.5)", lambda n: n**1.5),
    ("O(N^2)", lambda n: n**2),
    ("O(1/sqrt N)", lambda n: n**-0.5),
    ("O(1/N)", lambda n: 1.0 / n),
)


@dataclass(frozen=True)
class ScalingLaw:
    label: str
    tail_exponent: float
    residual: float
    note: str = ""

    def as_dict(self) -> dict[str, object]:
        return {
            "law": self.label,
            "tail_exponent": self.tail_exponent,
            "residual": self.residual,
            "note": self.note,
        }


def log_grid(low: int, high: int, points: int) -> list[int]:
    """Distinct integers spaced (roughly) evenly in log between ``low`` and ``high``."""
    raw = np.unique(np.round(np.geomspace(low, high, points)).astype(int))
    return [int(v) for v in raw]


def tail_exponent(
    sizes: Sequence[float] | FloatArray, values: Sequence[float] | FloatArray, points: int = 3
) -> float:
    n = np.asarray(sizes, dtype=float)
    v = np.asarray(values, dtype=float)
    ok = np.isfinite(v) & (v > 0)
    if ok.sum() < 2:
        return float("nan")
    ln_n, ln_v = np.log(n[ok][-points:]), np.log(v[ok][-points:])
    if np.ptp(ln_n) == 0:
        return float("nan")
    return float(np.polyfit(ln_n, ln_v, 1)[0])


def classify(
    sizes: Sequence[float],
    values: Sequence[float],
    *,
    tolerance: float = 0.03,
    upper_fraction: float = 0.4,
) -> ScalingLaw:
    """Best-fitting scaling form of ``values`` over ``sizes`` (see module docstring)."""
    n_all = np.asarray(sizes, dtype=float)
    v_all = np.asarray(values, dtype=float)
    finite = np.isfinite(v_all)
    if finite.sum() >= 2 and np.all(v_all[finite] == 0):
        return ScalingLaw("O(1)", 0.0, 0.0, "identically zero")
    start = int(len(n_all) * (1.0 - upper_fraction))
    n, v = n_all[start:], v_all[start:]
    ok = np.isfinite(v) & (v > 0)
    tail = tail_exponent(n_all, v_all)
    if ok.sum() < 4:
        return ScalingLaw("n/a", tail, float("nan"), "fewer than 4 positive finite values")
    note = "" if ok.all() else "classified on the positive finite values only"
    n, ln_v = n[ok], np.log(v[ok])
    if np.ptp(ln_v) < 0.02:
        return ScalingLaw("O(1)", tail, float(np.std(ln_v)), note)
    residuals: list[tuple[str, float]] = []
    for label, form in LAW_FORMS:
        ln_f = np.log(form(n))
        if not np.all(np.isfinite(ln_f)):
            continue
        offset = float(np.mean(ln_v - ln_f))
        residuals.append((label, float(np.sqrt(np.mean((ln_v - ln_f - offset) ** 2)))))
    best = min(r for _, r in residuals)
    label, residual = next((lab, r) for lab, r in residuals if r <= best + tolerance)
    slope, intercept = np.polyfit(n, ln_v, 1)
    exp_residual = float(np.sqrt(np.mean((ln_v - (slope * n + intercept)) ** 2)))
    if exp_residual < 0.5 * best and abs(slope) * float(np.ptp(n)) > 1.0:
        return ScalingLaw("exp(+N)" if slope > 0 else "exp(-N)", tail, exp_residual, note)
    if residual > 0.3:
        # integer tile / module counts make staircases; fall back on the tail exponent
        for power_label, power in _POWER_CLASSES:
            if not math.isnan(tail) and abs(tail - power) < 0.1:
                return ScalingLaw(power_label, tail, residual, "stepwise; class from tail exponent")
        exponent = "nan" if math.isnan(tail) else f"{tail:.2f}"
        return ScalingLaw(f"~N^{exponent}", tail, residual, "no simple form fits")
    return ScalingLaw(label, tail, residual, note)


_POWER_CLASSES = (
    ("O(1)", 0.0),
    ("O(sqrt N)", 0.5),
    ("O(N)", 1.0),
    ("O(N^1.5)", 1.5),
    ("O(N^2)", 2.0),
)
