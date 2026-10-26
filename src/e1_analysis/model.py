"""Measurement model of E1: signals, phase cycling and photon counts.

**Signals.** After the exposure, a phase-stepped mapping writes a nuclear observable onto the
electron. With e in [-1, 1] the mapped expectation, the electron is in m_s = 0 with
probability p = (1 + e) / 2. For a row with preparation phase phi (radians), receiver sign s
and n repetitions:
- ``zq_x``: e = s [A_zq g_zq(n) cos(theta) + D cos(2 phi + delta) + k] + b;
- ``zq_y``: e = s [A_zq g_zq(n) sin(theta) + D sin(2 phi + delta)] + b;
- ``sq``: e = A_sq g_sq(n) cos(phi - psi) + b;
- ``zz``: e = s [zz(n) + k] + b.

With the RF preparation off, only s k + b remains.

Here:
- ZQ coherence is invariant under the common phase phi;
- DQ (D) turns at 2 phi and SQ at phi, so the four-phase cycle isolates each;
- b is a receiver-independent background (a readout or normalisation offset). Receiver
  alternation, (x(+) - x(-)) / 2, cancels it;
- k is a spurious mapped signal that follows the receiver but needs no nuclear preparation
  (mapping crosstalk). It is added to the ZQ and ZZ correlators with RF on or off, and only
  the RF-off control can expose it;
- g(n) = exp(-gamma n) with the rate for the laser and echo setting, or any other decay given
  by the caller.

**Counts.** A shot gives Poisson photons with mean n0 [1 - C (1 - p)] (C: optical contrast).
The bright and dark references are p = 1 and p = 0.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np


@dataclass(frozen=True)
class Readout:
    """Averaged room-temperature readout (photon counting)."""

    n0: float = 0.03  # photons per shot from m_s = 0
    contrast: float = 0.30  # fractional count drop for m_s = -1
    t_overhead_us: float = 220.0  # per shot: init, polarisation, mapping, readout


@dataclass(frozen=True)
class Truth:
    """Parameters of a synthetic register (per repetition rates)."""

    a_zq: float = 0.576  # mapped ZQ amplitude at n = 0 (mapping 0.9 x p_n^2 = 0.64)
    a_sq: float = 0.72  # mapped SQ amplitude at n = 0 (mapping 0.9 x p_n = 0.8)
    theta: float = 0.0  # ZQ signal phase (radians)
    psi: float = 0.0  # SQ signal phase (radians)
    dq: float = 0.2  # residual DQ amplitude in the ZQ correlator (removed by the cycle)
    dq_phase: float = 0.3
    gamma_zq_on: float = 1.25e-5
    gamma_zq_off: float = 1.0e-6
    gamma_sq_on: float = 1.37e-3
    gamma_sq_off: float = 2.0e-5
    background: float = 0.0  # receiver-independent offset b of e
    spurious: float = 0.0  # receiver-following mapped signal k that needs no RF
    #: ZZ(n) per ZQ phase (degrees): zz_inf (1 - exp(-n / n_zz))
    zz_inf: dict[float, float] = field(default_factory=lambda: {0.0: -0.12, 120.0: -0.11,
                                                                240.0: 0.20})
    n_zz: float = 30_000.0
    #: optional non-exponential decays: name -> g(n); keys "zq_on", "sq_on", ...
    decays: dict[str, Callable[[float], float]] = field(default_factory=dict)

    def g(self, family: str, laser: str, n: float) -> float:
        key = f"{family}_{laser}"
        if key in self.decays:
            return self.decays[key](n)
        rate = getattr(self, f"gamma_{family}_{laser}")
        return math.exp(-rate * n)


def expected_e(t: Truth, sequence: str, phi_deg: float, receiver_sign: int, n_rep: int,
               laser: str = "on", rf: str = "on", zq_phase_deg: float = 0.0) -> float:
    """Mapped electron expectation e for one row (before counting noise)."""
    phi = math.radians(phi_deg)
    s = float(receiver_sign)
    if rf == "off":
        k = t.spurious if sequence in ("zq_x", "zz") else 0.0
        return s * k + t.background
    if sequence == "zq_x":
        return s * (t.a_zq * t.g("zq", laser, n_rep) * math.cos(t.theta)
                    + t.dq * math.cos(2 * phi + t.dq_phase) + t.spurious) + t.background
    if sequence == "zq_y":
        return s * (t.a_zq * t.g("zq", laser, n_rep) * math.sin(t.theta)
                    + t.dq * math.sin(2 * phi + t.dq_phase)) + t.background
    if sequence == "sq":
        return t.a_sq * t.g("sq", laser, n_rep) * math.cos(phi - t.psi) + t.background
    if sequence == "zz":
        z = t.zz_inf.get(float(zq_phase_deg), 0.0) * (1.0 - math.exp(-n_rep / t.n_zz))
        return s * (z + t.spurious) + t.background
    if sequence == "ref_bright":
        return 1.0
    if sequence == "ref_dark":
        return -1.0
    raise ValueError(sequence)


def mean_counts_per_shot(e: float, ro: Readout, scale: float = 1.0) -> float:
    p = min(max((1.0 + e) / 2.0, 0.0), 1.0)
    return scale * ro.n0 * (1.0 - ro.contrast * (1.0 - p))


def sample_counts(e: float, shots: int, ro: Readout, rng: np.random.Generator,
                  scale: float = 1.0) -> int:
    return int(rng.poisson(shots * mean_counts_per_shot(e, ro, scale)))


def var_e_per_shot(e: float, ro: Readout) -> float:
    """Variance of the estimate of e from one shot (Poisson counting, ideal references)."""
    mu = mean_counts_per_shot(e, ro)
    return 4.0 * mu / (ro.n0 * ro.contrast) ** 2
