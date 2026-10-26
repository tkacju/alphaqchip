"""Dephasing mechanisms of N@C60-C9H8O from its measured coherences (Chen et al. 2026).

**The idea.** Two classes of dephasing noise act on an S = 3/2 manifold. A coherence |m><m'|
picks up the phase

    (m - m') phi_1(t) + (m^2 - m'^2) phi_2(t)

- **S_z-linear noise** (phi_1): magnetic-field noise from nuclear or electron spin baths, and
  modulation of the 14N hyperfine A(t) m_I S_z at fixed m_I.
- **S_z^2 noise** (phi_2): modulation of the zero-field splitting by lattice motion.

**The measured coherences separate them:**

| coherence | measured T2 | Delta m | Delta(m^2) |
|---|---|---|---|
| central single-quantum (-1/2 <-> +1/2) | 7.63 us | 1 | 0 |
| double-quantum (-3/2 <-> +1/2) | 3.68 us | 2 | 2 |
| triple-quantum cat (-3/2 <-> +3/2) | 2.27 us | 3 | 0 |

The central and cat coherences are blind to S_z^2 noise. They give the S_z-linear scaling with
coherence order on their own, and the double-quantum decay then bounds any S_z^2 part.

**Bath spectrum.** CPMG gives T2(n) ~ n^0.62. A Gaussian Ornstein-Uhlenbeck (Lorentzian
spectrum) bath is fitted to the Hahn T2 and that scaling by filter-function integrals. This
yields the rms frequency noise b and the correlation time tau_c that every prediction here uses.

**Assumption (flagged).** The single-quantum T2 of 7.63 us is taken to be the central
transition, the strongest line of the powder spectrum. :func:`order_analysis` also reports the
alternative, a satellite with Delta(m^2) = 2.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares

FloatArray = npt.NDArray[np.float64]

MEASURED = {"T2_sq": 7.63e-6, "T2_dq": 3.68e-6, "T2_tq": 2.27e-6, "T2_cpmg": 38.2e-6,
            "cpmg_exponent": 0.62, "T1": 174e-6}


# ------------------------------------------------------------- coherence-order analysis
def order_analysis(
    t2_sq: float = MEASURED["T2_sq"],
    t2_dq: float = MEASURED["T2_dq"],
    t2_tq: float = MEASURED["T2_tq"],
    rel_unc: float = 0.10,
    samples: int = 20000,
    seed: int = 1,
) -> dict[str, Any]:
    """S_z-linear scaling exponent p (rate ~ Delta m^p) from the central and cat coherences,
    the double-quantum rate predicted by it, and the S_z^2 (ZFS-modulation) rate that the
    measured double-quantum decay allows, with T2s resampled +-``rel_unc`` (lognormal)."""

    def one(sq: float, dq: float, tq: float) -> tuple[float, float]:
        g_sq, g_dq, g_tq = 1 / sq, 1 / dq, 1 / tq
        p = math.log(g_tq / g_sq) / math.log(3.0)
        g_dq_lin = g_sq * 2.0**p
        return p, g_dq - g_dq_lin

    p0, r0 = one(t2_sq, t2_dq, t2_tq)
    rng = np.random.default_rng(seed)
    sig = math.log1p(rel_unc)
    ps, rs = [], []
    for _ in range(samples):
        f = np.exp(rng.normal(0.0, sig, 3))
        p, r = one(t2_sq * f[0], t2_dq * f[1], t2_tq * f[2])
        ps.append(p)
        rs.append(r)
    rs_arr = np.array(rs)
    upper = float(np.quantile(rs_arr, 0.95))
    # alternative: the single-quantum T2 is a satellite (Delta m = 1, Delta m^2 = 2). Then
    # G_sq = G1 + 2 G2, G_dq = G1 2^p + 2 G2, G_tq = G1 3^p: solve for (G1, p, G2).
    g_sq, g_dq, g_tq = 1 / t2_sq, 1 / t2_dq, 1 / t2_tq

    def alt(p: float) -> float:
        g1 = g_tq / 3.0**p
        return (g_sq - g1) - (g_dq - g1 * 2.0**p)  # both equal 2 G2

    try:
        p_alt = brentq(alt, 0.05, 4.0)
        g1_alt = g_tq / 3.0**p_alt
        g2_alt = 0.5 * (g_sq - g1_alt)
        alternative = {"p_Sz_linear": p_alt, "Sz2_rate_per_us": g2_alt * 1e-6,
                       "Sz_linear_share_of_sq": g1_alt / g_sq}
    except ValueError:
        alternative = {"solution": "none in 0.05 < p < 4"}
    return {
        "assumption": "single-quantum T2 measured on the central transition (Delta m^2 = 0)",
        "alternative_if_sq_is_a_satellite": alternative,
        "p_Sz_linear": p0,
        "p_ci95": (float(np.quantile(ps, 0.025)), float(np.quantile(ps, 0.975))),
        "dq_rate_from_Sz_linear_only_per_us": (1 / t2_sq) * 2**p0 * 1e-6,
        "dq_rate_measured_per_us": 1e-6 / t2_dq,
        "Sz2_rate_point_estimate_per_us": r0 * 1e-6,
        "Sz2_rate_upper95_per_us": upper * 1e-6,
        "Sz2_limited_T2_lower95_us_for_Delta_m2_2": (1e6 / upper) if upper > 0 else math.inf,
        "share_of_dq_decay_Sz2_upper95": max(0.0, upper * t2_dq),
        "interpretation": {
            "p~1": "Lorentzian (non-Gaussian) or intermediate-correlation noise",
            "p~2": "Gaussian white (motionally narrowed) noise",
            "p~2/3": "Gaussian quasi-static noise under echo",
        },
    }


# ------------------------------------------------------------- filter functions (OU bath)
def _switching(n: int, t: float) -> FloatArray:
    """Pulse times of CPMG-n (n = 1: Hahn) over total time t: pi pulses at
    t (2k - 1)/(2n), k = 1..n. Returns the segment boundaries including 0 and t."""
    pulses = [t * (2 * k - 1) / (2 * n) for k in range(1, n + 1)]
    return np.array([0.0, *pulses, t])


def _filter_abs2(w: float, n: int, t: float) -> float:
    """|Y(w)|^2 for the +-1 switching function of CPMG-n (total time t)."""
    b = _switching(n, t)
    y = 0.0 + 0.0j
    for k in range(len(b) - 1):
        s = 1.0 if k % 2 == 0 else -1.0
        if w == 0.0:
            y += s * (b[k + 1] - b[k])
        else:
            y += s * (np.exp(1j * w * b[k + 1]) - np.exp(1j * w * b[k])) / (1j * w)
    return float(abs(y) ** 2)


def ou_phase_variance(b: float, tau_c: float, n: int, t: float) -> float:
    """<phi^2> of CPMG-n over total time t for an Ornstein-Uhlenbeck frequency noise with
    variance b^2 (rad/s)^2 and correlation <dw(t1) dw(t2)> = b^2 exp(-|t1 - t2|/tau_c).
    Exact time-domain double integral over the piecewise-constant +-1 switching function."""
    edges = _switching(n, t)
    seg = list(itertools.pairwise(edges))
    tau = tau_c
    total = 0.0
    for i, (a1, b1) in enumerate(seg):
        s_i = 1.0 if i % 2 == 0 else -1.0
        length = b1 - a1
        total += 2.0 * tau * (length - tau * (1.0 - math.exp(-length / tau)))
        for j in range(i + 1, len(seg)):
            a2, b2 = seg[j]
            s_j = 1.0 if j % 2 == 0 else -1.0
            cross = tau * tau * (
                math.exp(-(a2 - b1) / tau) - math.exp(-(a2 - a1) / tau)
                - math.exp(-(b2 - b1) / tau) + math.exp(-(b2 - a1) / tau)
            )
            total += 2.0 * s_i * s_j * cross
    return b * b * total


def ou_phase_variance_spectral(b: float, tau_c: float, n: int, t: float) -> float:
    """The same quantity by the filter-function integral (independent cross-check)."""
    def integrand(w: float) -> float:
        return 2 * b * b * tau_c / (1 + (w * tau_c) ** 2) * _filter_abs2(w, n, t)

    peak = math.pi * n / t
    edges = [0.0, 0.5 * peak, 2.0 * peak, 8.0 * peak, 50.0 * peak, 400.0 * peak]
    total = 0.0
    for a, c in itertools.pairwise(edges):
        total += quad(integrand, a, c, limit=400)[0]
    total += quad(integrand, edges[-1], np.inf, limit=200)[0]
    return 2.0 * total / (2.0 * math.pi)


def ou_t2(b: float, tau_c: float, n: int, scale: float = 1.0) -> float:
    """1/e decay time of exp(-scale^2 <phi^2>/2) for CPMG-n (``scale``: coupling multiplier,
    e.g. the coherence order)."""
    def f(t: float) -> float:
        return 0.5 * scale * scale * ou_phase_variance(b, tau_c, n, t) - 1.0

    hi = 1e-6
    while f(hi) < 0:
        hi *= 2.0
        if hi > 1.0:
            return math.inf
    return float(brentq(f, hi / 2.0 if f(hi / 2.0) < 0 else 1e-12, hi, rtol=1e-6))


@dataclass(frozen=True)
class OUFit:
    b: float  # rms frequency noise (rad/s)
    tau_c: float  # correlation time (s)
    t2_by_n: dict[int, float]
    residual: float


def fit_ou(
    t2_hahn: float = MEASURED["T2_sq"], exponent: float = MEASURED["cpmg_exponent"],
    ns: tuple[int, ...] = (1, 2, 4, 8, 16),
) -> OUFit:
    """(b, tau_c) of an OU bath that gives the Hahn T2 and T2(n) ~ n^exponent over ``ns``."""
    targets = np.array([t2_hahn * n**exponent for n in ns])

    def resid(x: FloatArray) -> FloatArray:
        b, tau = 10 ** x[0], 10 ** x[1]
        return np.log(np.array([ou_t2(b, tau, n) for n in ns]) / targets)

    best = None
    for tau0 in (1e-6, 1e-5, 1e-4):
        x0 = np.array([math.log10(2 / t2_hahn), math.log10(tau0)])
        sol = least_squares(resid, x0, bounds=([3.0, -9.0], [9.0, -2.0]))
        if best is None or sol.cost < best.cost:
            best = sol
    assert best is not None
    b, tau = 10 ** best.x[0], 10 ** best.x[1]
    return OUFit(b=b, tau_c=tau, t2_by_n={n: ou_t2(b, tau, n) for n in ns},
                 residual=float(np.sqrt(np.mean(best.fun**2))))


def deuteration_scaling(fit: OUFit, gamma_ratio: float = 6.5144) -> dict[str, float]:
    """If the noise is a 1H flip-flop bath: b ~ gamma_n (hyperfine) and tau_c ~ 1/gamma_n^2
    (nuclear dipolar flip-flops), so 2H has b / r and tau_c r^2 with r = gamma_1H/gamma_2H.
    Returns the Hahn and CPMG-16 T2 of the deuterated bath (bath-limited, before T1)."""
    b, tau = fit.b / gamma_ratio, fit.tau_c * gamma_ratio**2
    return {"T2_hahn_s": ou_t2(b, tau, 1), "T2_cpmg16_s": ou_t2(b, tau, 16),
            "b": b, "tau_c": tau}
