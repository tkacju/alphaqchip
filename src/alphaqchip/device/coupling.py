"""Coupling strengths from geometry / link parameters.

Each mechanism maps a :class:`~alphaqchip.core.models.Coupling` (plus the
spins it connects) to a coupling constant in Hz or an entanglement rate.

* magnetic dipolar: point-dipole formula (real physics, :mod:`alphaqchip.spin.tensors`)
* hyperfine / exchange: must be supplied as data (``strength``); a TOY
  exponential distance law is available for exploratory exchange couplings
* optical (heralded): rate = attempt_rate * success_probability
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from alphaqchip.spin.tensors import dipolar_secular_ee, dipolar_secular_en

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray

__all__ = [
    "dipolar_coupling_ee",
    "dipolar_coupling_en",
    "exchange_coupling_toy",
    "heralded_entanglement_rate",
]


def dipolar_coupling_ee(
    distance_m: ArrayLike, g1: ArrayLike, g2: ArrayLike, angle_deg: float = 90.0
) -> FloatArray:
    """Secular electron-electron dipolar coupling (Hz), sign included."""
    return dipolar_secular_ee(distance_m, np.deg2rad(angle_deg), g1, g2)


def dipolar_coupling_en(
    distance_m: ArrayLike, g_e: ArrayLike, gamma_n_hz_per_t: ArrayLike, angle_deg: float = 90.0
) -> FloatArray:
    return dipolar_secular_en(distance_m, gamma_n_hz_per_t, np.deg2rad(angle_deg), g_e)


def exchange_coupling_toy(
    distance_m: ArrayLike, j0_hz: ArrayLike, decay_length_m: ArrayLike
) -> FloatArray:
    """TOY exchange law J = J0 exp(-r / lambda). Not a physical model of any linker."""
    r = np.asarray(distance_m, dtype=float)
    return np.asarray(j0_hz, dtype=float) * np.exp(-r / np.asarray(decay_length_m, dtype=float))


def heralded_entanglement_rate(
    attempt_rate_hz: ArrayLike, success_probability: ArrayLike
) -> FloatArray:
    return np.asarray(attempt_rate_hz, dtype=float) * np.asarray(success_probability, dtype=float)
