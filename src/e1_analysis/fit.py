"""Weighted decay fits with covariance.

``fit_complex_decay`` fits z(n) = A exp(-gamma n) exp(i theta) to the two quadratures of a
phase-cycled coherence signal. ``fit_real_decay`` fits y(n) = A exp(-gamma n).

**No constraint on gamma.** A protected ZQ coherence can decay so slowly that its estimate
scatters around zero; clipping it at zero would bias both the ratio and its interval.

**Uncertainty.** Standard errors come from the inverse curvature of the weighted residuals.
They are inflated by sqrt(chi2 / dof) when that exceeds 1, so overdispersion from drift or
model mismatch widens the interval instead of being ignored. The chi2 p-value is the
model-adequacy check.

**Profile bounds.** When a coherence dies before the first non-zero exposure, the curvature
is no guide. ``profile_gamma_bounds`` then gives the k-sigma interval of gamma from the
profile chi2. The complex amplitude is profiled out in closed form: for a fixed gamma the
model is linear in A exp(i theta). This bound decides FAIL in that regime.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt
from scipy import optimize, stats

FloatArray = npt.NDArray[np.float64]


@dataclass(frozen=True)
class DecayFit:
    amplitude: float
    gamma: float
    theta: float
    cov: FloatArray  # (A, gamma, theta), inflated
    chi2: float
    dof: int
    p_value: float
    inflation: float  # the factor applied to the standard errors (>= 1)
    n_max: int

    @property
    def gamma_se(self) -> float:
        return float(math.sqrt(max(self.cov[1, 1], 0.0)))

    @property
    def amplitude_se(self) -> float:
        return float(math.sqrt(max(self.cov[0, 0], 0.0)))

    def as_dict(self) -> dict[str, float | int]:
        return {"amplitude": self.amplitude, "amplitude_se": self.amplitude_se,
                "gamma": self.gamma, "gamma_se": self.gamma_se, "theta": self.theta,
                "chi2": self.chi2, "dof": self.dof, "p_value": self.p_value,
                "inflation": self.inflation, "n_max": self.n_max}


def _initial(n: FloatArray, mag: FloatArray) -> tuple[float, float]:
    a0 = float(mag[np.argmin(n)])
    ok = (mag > 0.05 * max(a0, 1e-12)) & (n > 0)
    if np.any(ok) and a0 > 0:
        g0 = float(np.median(-np.log(mag[ok] / a0) / n[ok]))
    else:
        g0 = 1.0 / max(float(np.max(n)), 1.0)
    return a0, g0


def fit_complex_decay(n: npt.ArrayLike, x: npt.ArrayLike, y: npt.ArrayLike,
                      var_x: npt.ArrayLike, var_y: npt.ArrayLike) -> DecayFit:
    nn = np.asarray(n, dtype=float)
    xx, yy = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    sx, sy = np.sqrt(np.asarray(var_x, dtype=float)), np.sqrt(np.asarray(var_y, dtype=float))
    a0, g0 = _initial(nn, np.hypot(xx, yy))
    k0 = int(np.argmin(nn))
    th0 = math.atan2(float(yy[k0]), float(xx[k0]))
    scale = 1.0 / max(float(np.max(nn)), 1.0)

    def res(p: FloatArray) -> FloatArray:
        a, g, th = p
        e = a * np.exp(-g * nn)
        return np.concatenate([(xx - e * math.cos(th)) / sx, (yy - e * math.sin(th)) / sy])

    def jac(p: FloatArray) -> FloatArray:
        a, g, th = p
        e = np.exp(-g * nn)
        c, s = math.cos(th), math.sin(th)
        jx = np.stack([-e * c / sx, a * nn * e * c / sx, a * e * s / sx], axis=1)
        jy = np.stack([-e * s / sy, a * nn * e * s / sy, -a * e * c / sy], axis=1)
        return np.concatenate([jx, jy])

    sol = optimize.least_squares(res, np.array([a0, g0, th0]), jac=jac,
                                 x_scale=np.array([max(a0, 1e-3), scale, 1.0]), method="lm")
    return _finish(sol.x, res, jac, 2 * len(nn) - 3, int(np.max(nn)))


def fit_real_decay(n: npt.ArrayLike, y: npt.ArrayLike, var: npt.ArrayLike) -> DecayFit:
    nn = np.asarray(n, dtype=float)
    yy = np.asarray(y, dtype=float)
    sy = np.sqrt(np.asarray(var, dtype=float))
    a0, g0 = _initial(nn, np.abs(yy))
    a0 = a0 if yy[int(np.argmin(nn))] >= 0 else -a0
    scale = 1.0 / max(float(np.max(nn)), 1.0)

    def res(p: FloatArray) -> FloatArray:
        a, g, _ = p
        return np.asarray((yy - a * np.exp(-g * nn)) / sy)

    def jac(p: FloatArray) -> FloatArray:
        a, g, _ = p
        e = np.exp(-g * nn)
        return np.stack([-e / sy, a * nn * e / sy, np.zeros_like(nn)], axis=1)

    sol = optimize.least_squares(lambda p: res(np.array([p[0], p[1], 0.0])),
                                 np.array([a0, g0]),
                                 jac=lambda p: jac(np.array([p[0], p[1], 0.0]))[:, :2],
                                 x_scale=np.array([max(abs(a0), 1e-3), scale]), method="lm")
    return _finish(np.array([sol.x[0], sol.x[1], 0.0]), res, jac, len(nn) - 2,
                   int(np.max(nn)), fixed_theta=True)


def _finish(p: FloatArray, res: object, jac: object, dof: int, n_max: int,
            fixed_theta: bool = False) -> DecayFit:
    r = res(p)  # type: ignore[operator]
    j = jac(p)  # type: ignore[operator]
    if fixed_theta:
        j = j[:, :2]
    chi2 = float(np.sum(r**2))
    try:
        cov = np.linalg.inv(j.T @ j)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(j.T @ j)
    infl = math.sqrt(chi2 / dof) if dof > 0 and chi2 > dof else 1.0
    cov = cov * infl**2
    if fixed_theta:
        full = np.zeros((3, 3))
        full[:2, :2] = cov
        cov = full
    pval = float(stats.chi2.sf(chi2, dof)) if dof > 0 else 1.0
    return DecayFit(float(p[0]), float(p[1]), float(p[2]), cov, chi2, dof, pval, infl, n_max)


def profile_gamma_bounds(n: npt.ArrayLike, x: npt.ArrayLike, y: npt.ArrayLike,
                         var_x: npt.ArrayLike, var_y: npt.ArrayLike, k: float = 3.0
                         ) -> tuple[float, float, float]:
    """(gamma_best, gamma_lo, gamma_hi): profile-chi2 interval chi2 <= min + k^2 x inflation.
    An unbounded side is returned as -inf or +inf."""
    nn = np.asarray(n, dtype=float)
    z = np.asarray(x, dtype=float) + 1j * np.asarray(y, dtype=float)
    w = 2.0 / (np.asarray(var_x, dtype=float) + np.asarray(var_y, dtype=float))
    nmax = max(float(np.max(nn)), 1.0)

    def chi2(g: float) -> float:
        e = np.exp(-g * nn)
        c = np.sum(w * z * e) / np.sum(w * e * e)
        return float(np.sum(w * np.abs(z - c * e) ** 2))

    u = np.concatenate([-np.logspace(1, -4, 60), [0.0], np.logspace(-4, 3, 160)])
    vals = np.array([chi2(v / nmax) for v in u])
    i = int(np.argmin(vals))
    res = optimize.minimize_scalar(chi2, bracket=(u[max(i - 1, 0)] / nmax, u[i] / nmax,
                                                  u[min(i + 1, len(u) - 1)] / nmax))
    g_best, c_min = float(res.x), float(res.fun)
    dof = max(2 * len(nn) - 3, 1)
    infl = max(1.0, c_min / dof)
    level = c_min + k * k * infl

    def side(lo: float, hi: float) -> float:
        return float(optimize.brentq(lambda g: chi2(g) - level, lo, hi))

    below = [v / nmax for v in u if v / nmax < g_best and chi2(v / nmax) > level]
    above = [v / nmax for v in u if v / nmax > g_best and chi2(v / nmax) > level]
    g_lo = side(max(below), g_best) if below else -math.inf
    g_hi = side(g_best, min(above)) if above else math.inf
    return g_best, g_lo, g_hi
