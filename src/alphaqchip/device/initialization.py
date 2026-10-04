"""Initialisation physics.

Thermal polarisation of a two-level system with splitting f at temperature T
(Boltzmann)::

    P = tanh(h f / (2 k_B T)),   preparation error = (1 - P) / 2

At 300 K and f = 9.8 GHz (g = 2, B = 0.35 T) this gives P ≈ 1.6e-3: thermal
initialisation of electron spins at room temperature is essentially a fully
mixed state. Room-temperature architectures need optical pumping, spin transfer
from a polarised partner, or measurement-based reset.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import numpy.typing as npt

from alphaqchip.core.constants import BOLTZMANN_K, PLANCK_H

FloatArray = npt.NDArray[np.float64]
ArrayLike = float | FloatArray


def thermal_polarization(frequency_hz: ArrayLike, temperature_k: ArrayLike) -> FloatArray:
    f = np.abs(np.asarray(frequency_hz, dtype=float))
    t = np.asarray(temperature_k, dtype=float)
    return np.tanh(PLANCK_H * f / (2.0 * BOLTZMANN_K * t))


def thermal_init_error(frequency_hz: ArrayLike, temperature_k: ArrayLike) -> FloatArray:
    return 0.5 * (1.0 - thermal_polarization(frequency_hz, temperature_k))


def compose_errors(errors: Sequence[ArrayLike]) -> FloatArray:
    """Probability that at least one of independent steps fails: 1 - prod(1 - e_i)."""
    if not errors:
        return np.asarray(0.0)
    survival = np.ones_like(np.asarray(errors[0], dtype=float))
    for err in errors:
        survival = survival * (1.0 - np.clip(np.asarray(err, dtype=float), 0.0, 1.0))
    return 1.0 - survival
