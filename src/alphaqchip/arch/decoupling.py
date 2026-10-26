"""Hamiltonian engineering for dipolar molecular-spin arrays (Solution 2 of the 2D-addressing
problem): how much same-class coupling global decoupling sequences leave, and whether
selected inter-class couplings can be kept.

**Two qubit encodings, each a like-spin (same-class) secular dipolar pair with coupling T:**
- **Spin 1/2:** H = (T/4) s_z s_z - (T/8)(s_x s_x + s_y s_y) = (T/8)(3 s_z s_z - s.s), purely
  anisotropic.
- **S = 3/2 central transition** (|<+1/2|S+|-1/2>| = 2): H = (T/4) s_z s_z - (T/2)(s_x s_x +
  s_y s_y) = (T/4)[(3 s_z s_z - s.s) - s.s]. Its isotropic part -(T/4) s.s commutes with every
  collective rotation, so no global sequence removes it.

**Sequences** (ideal instantaneous collective pi/2 pulses):
- WAHUHA-4: tau X tau -Y 2tau Y tau -X tau;
- MREV-8: two WAHUHA blocks with phase-alternated pulses.

The effective (average) Hamiltonian of one cycle is H_eff = i log(U_cycle)/T_c. Its norm against
the bare coupling gives the residual fraction, as a function of T T_c.

**Inter-class gates under decoupling.** Classes A and B are detuned by Delta >> T. Under a
synchronised collective WAHUHA cycle, their z z coupling survives in the z toggling frame only,
so it is scaled by about 1/3 (:func:`heteronuclear_scaling`) and CZ gates slow by about 3x.
Same-class residuals of three or more spins are second order in T T_c
(:func:`cluster_residual`).
"""

from __future__ import annotations

import math

import numpy as np
import numpy.typing as npt
from scipy.linalg import expm, logm

ComplexArray = npt.NDArray[np.complex128]

_I = np.eye(2, dtype=complex)
_X = np.array([[0, 1], [1, 0]], dtype=complex)
_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
_Z = np.diag([1.0, -1.0]).astype(complex)


def _op(single: ComplexArray, k: int, n: int) -> ComplexArray:
    out = np.array([[1.0 + 0j]])
    for j in range(n):
        out = np.kron(out, single if j == k else _I)
    return out


def pair_hamiltonian(t_hz: float, encoding: str, n: int = 2, i: int = 0, j: int = 1,
                     like: bool = True) -> ComplexArray:
    """Secular dipolar coupling (2 pi rad/s) between spins i, j of n: like (same class) or
    unlike (different classes: z z only)."""
    zz = _op(_Z, i, n) @ _op(_Z, j, n)
    xx = _op(_X, i, n) @ _op(_X, j, n)
    yy = _op(_Y, i, n) @ _op(_Y, j, n)
    if not like:
        return 2 * math.pi * t_hz / 4.0 * zz
    ff = 1.0 / 8.0 if encoding == "spin_half" else 0.5
    return 2 * math.pi * t_hz * (zz / 4.0 - ff * (xx + yy))


def collective(axis: str, angle: float, n: int, which: list[int] | None = None) -> ComplexArray:
    which = list(range(n)) if which is None else which
    g = {"x": _X, "y": _Y, "-x": -_X, "-y": -_Y}[axis]
    gen = sum(_op(g, k, n) for k in which)
    return expm(-1j * angle / 2.0 * gen)


def wahuha_cycle(h: ComplexArray, tau: float, n: int, mrev: bool = False
                 ) -> tuple[ComplexArray, float]:
    """Cycle propagator and duration for WAHUHA-4 (or MREV-8) with free evolution under h."""
    def free(t: float) -> ComplexArray:
        return expm(-1j * h * t)

    p = math.pi / 2
    seq = [free(tau), collective("x", p, n), free(tau), collective("-y", p, n), free(2 * tau),
           collective("y", p, n), free(tau), collective("-x", p, n), free(tau)]
    if mrev:
        seq += [free(tau), collective("-x", p, n), free(tau), collective("-y", p, n), free(2 * tau),
                collective("y", p, n), free(tau), collective("x", p, n), free(tau)]
    u = np.eye(2**n, dtype=complex)
    for s in seq:
        u = s @ u
    return u, (12 if mrev else 6) * tau


def residual_fraction(t_hz: float, encoding: str, cycle_times_over_t: list[float],
                      mrev: bool = False) -> list[dict[str, float]]:
    """||H_eff|| / ||H_dd|| for a like pair, cycle time T_c = x / T for x in the list."""
    h = pair_hamiltonian(t_hz, encoding)
    norm0 = np.linalg.norm(h, 2)
    out = []
    for x in cycle_times_over_t:
        tc = x / t_hz
        tau = tc / (12.0 if mrev else 6.0)
        u, tcyc = wahuha_cycle(h, tau, 2, mrev)
        h_eff = 1j * logm(u) / tcyc
        h_eff -= np.trace(h_eff) / 4.0 * np.eye(4)
        out.append({"T_times_Tc": x, "residual_fraction": float(np.linalg.norm(h_eff, 2) / norm0)})
    return out


def cluster_residual(couplings_hz: dict[tuple[int, int], float], n: int, encoding: str,
                     cycle_s: float, mrev: bool = False) -> float:
    """||H_eff|| / ||H_dd|| of an n-spin like cluster (pair couplings T_ij in Hz) under one
    WAHUHA (or MREV-8) cycle of length ``cycle_s``. A pair alone is cancelled exactly for spin
    1/2; with three or more spins the non-commuting pair terms leave a residual that grows with
    T T_c (second-order average Hamiltonian)."""
    h = np.zeros((2**n, 2**n), dtype=complex)
    for (i, j), t in couplings_hz.items():
        h = h + pair_hamiltonian(t, encoding, n, i, j)
    norm0 = np.linalg.norm(h, 2)
    tau = cycle_s / (12.0 if mrev else 6.0)
    u, tcyc = wahuha_cycle(h, tau, n, mrev)
    h_eff = 1j * logm(u) / tcyc
    h_eff -= np.trace(h_eff) / 2**n * np.eye(2**n)
    return float(np.linalg.norm(h_eff, 2) / norm0)


def heteronuclear_scaling(t_hz: float, delta_hz: float, cycle_s: float) -> float:
    """Fraction of the inter-class zz coupling kept under a synchronised collective WAHUHA cycle
    (broadband pulses on both classes). Two unlike spins: offsets +-delta/2 in a common
    rotating frame and the full dipolar coupling. With delta >> 1/T_c the toggling-frame xx and
    yy terms between unlike spins average out, and z z survives for 1/3 of the cycle. Returns
    the z z coefficient of H_eff relative to the bare T/4."""
    n = 2
    h = (2 * math.pi * delta_hz / 2.0 * (_op(_Z, 0, n) - _op(_Z, 1, n)) / 2.0
         + pair_hamiltonian(t_hz, "spin_half", n, 0, 1, like=True))
    tau = cycle_s / 6.0
    u, tcyc = wahuha_cycle(h, tau, n)
    h_eff = 1j * logm(u) / tcyc
    zz = _op(_Z, 0, n) @ _op(_Z, 1, n)
    coeff = float(np.real(np.trace(zz @ h_eff)) / 4.0)
    return coeff / (2 * math.pi * t_hz / 4.0)
