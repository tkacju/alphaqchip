"""Noise channels and idle errors (textbook relations, vectorised over MC samples).

Pauli-twirl approximation of amplitude + phase damping
------------------------------------------------------
A qubit idling for time ``t`` with relaxation time T1 and coherence time T2 has
Pauli-transfer-matrix diagonal ``(1, e^{-t/T2}, e^{-t/T2}, e^{-t/T1})`` after
twirling away the non-unital part. Matching a Pauli channel
``lambda_x = 1 - 2(p_y + p_z)``, ``lambda_z = 1 - 2(p_x + p_y)`` gives::

    p_x = p_y = (1 - e^{-t/T1}) / 4
    p_z      = (1 - e^{-t/T2}) / 2 - (1 - e^{-t/T1}) / 4

(e.g. Ghosh, Fowler & Geller, PRA 86, 062318 (2012)). ``p_z >= 0`` requires
``T2 <= 2 T1``; violations are clipped and should be flagged by callers.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


def pauli_twirled_idle(
    t: ArrayLike, T1: ArrayLike, T2: ArrayLike
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Return (p_x, p_y, p_z) of the Pauli-twirled idle channel."""
    t, T1, T2 = (np.asarray(x, dtype=float) for x in (t, T1, T2))
    p_amp = -np.expm1(-t / T1)
    px = 0.25 * p_amp
    pz = np.clip(-0.5 * np.expm1(-t / T2) - 0.25 * p_amp, 0.0, None)
    return px, px.copy(), pz


def idle_process_infidelity(t: ArrayLike, T1: ArrayLike, T2: ArrayLike) -> FloatArray:
    """Total Pauli error probability p_x + p_y + p_z during an idle of length t."""
    px, py, pz = pauli_twirled_idle(t, T1, T2)
    return px + py + pz


def average_from_process_infidelity(p_process: ArrayLike, dimension: int) -> FloatArray:
    """Average gate infidelity from process (entanglement) infidelity: r = d/(d+1) * p."""
    return np.asarray(p_process, dtype=float) * dimension / (dimension + 1.0)


def process_from_average_infidelity(r_average: ArrayLike, dimension: int) -> FloatArray:
    return np.asarray(r_average, dtype=float) * (dimension + 1.0) / dimension


def ramsey_decay_quasistatic(t: ArrayLike, sigma_hz: ArrayLike) -> FloatArray:
    """Ramsey envelope for Gaussian quasi-static frequency noise with std ``sigma_hz`` (Hz).

    <cos(2 pi delta t)> over delta ~ N(0, sigma^2) = exp(-(2 pi sigma t)^2 / 2).
    """
    t, sigma = np.asarray(t, dtype=float), np.asarray(sigma_hz, dtype=float)
    return np.exp(-0.5 * (2.0 * np.pi * sigma * t) ** 2)


def t2_star_from_quasistatic(sigma_hz: ArrayLike) -> FloatArray:
    """1/e time of :func:`ramsey_decay_quasistatic`: T2* = sqrt(2) / (2 pi sigma)."""
    return np.sqrt(2.0) / (2.0 * np.pi * np.asarray(sigma_hz, dtype=float))
