"""Interaction tensors and point-dipole couplings (SI, results in Hz).

Point-dipole interaction between two electron spins (g1, g2), vector r::

    H/h = S1 . D . S2,   D = (mu0 / 4 pi) g1 g2 muB^2 / (h r^3) (1 - 3 r_hat r_hat^T)

For weakly coupled, frequency-detuned qubits only the secular part
``d S1z S2z`` with ``d = (mu0/4pi) g1 g2 muB^2 (1 - 3 cos^2 theta) / (h r^3)``
matters (theta: angle between r and B). Two free electrons 1 nm apart couple
with |d| ≈ 52 MHz at theta = 90°.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from alphaqchip.core.constants import BOHR_MAGNETON, FREE_ELECTRON_G, PLANCK_H, VACUUM_PERMEABILITY
from alphaqchip.core.models import TensorSpec

FloatArray = npt.NDArray[np.float64]


def rotation_zyz(alpha_deg: float, beta_deg: float, gamma_deg: float) -> FloatArray:
    """Active rotation R = Rz(alpha) Ry(beta) Rz(gamma)."""
    a, b, g = np.deg2rad([alpha_deg, beta_deg, gamma_deg])

    def rz(x: float) -> FloatArray:
        c, s = np.cos(x), np.sin(x)
        return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

    def ry(x: float) -> FloatArray:
        c, s = np.cos(x), np.sin(x)
        return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])

    return rz(a) @ ry(b) @ rz(g)


def tensor_matrix(
    principal: tuple[float, float, float], euler_zyz_deg: tuple[float, float, float]
) -> FloatArray:
    rot = rotation_zyz(*euler_zyz_deg)
    return rot @ np.diag(principal) @ rot.T


def tensor_from_spec(spec: TensorSpec, unit: str) -> FloatArray:
    values = tuple(v.magnitude(unit) for v in spec.principal_values)
    return tensor_matrix((values[0], values[1], values[2]), spec.euler_zyz_deg)


def dipolar_prefactor_ee(g1: float = FREE_ELECTRON_G, g2: float = FREE_ELECTRON_G) -> float:
    """(mu0/4pi) g1 g2 muB^2 / h in Hz m^3."""
    return VACUUM_PERMEABILITY / (4.0 * np.pi) * g1 * g2 * BOHR_MAGNETON**2 / PLANCK_H


def dipolar_tensor_ee(
    r_vec_m: FloatArray, g1: float = FREE_ELECTRON_G, g2: float = FREE_ELECTRON_G
) -> FloatArray:
    r_vec = np.asarray(r_vec_m, dtype=float)
    r = float(np.linalg.norm(r_vec))
    if r <= 0:
        raise ValueError("spins must be separated")
    r_hat = r_vec / r
    return dipolar_prefactor_ee(g1, g2) / r**3 * (np.eye(3) - 3.0 * np.outer(r_hat, r_hat))


def dipolar_secular_ee(
    distance_m: float | FloatArray,
    theta_rad: float | FloatArray = np.pi / 2,
    g1: float | FloatArray = FREE_ELECTRON_G,
    g2: float | FloatArray = FREE_ELECTRON_G,
) -> FloatArray:
    """Secular electron-electron dipolar coupling d (Hz); sign included."""
    r = np.asarray(distance_m, dtype=float)
    angular = 1.0 - 3.0 * np.cos(np.asarray(theta_rad, dtype=float)) ** 2
    pref = (
        VACUUM_PERMEABILITY
        / (4.0 * np.pi)
        * np.asarray(g1)
        * np.asarray(g2)
        * BOHR_MAGNETON**2
        / PLANCK_H
    )
    return pref * angular / r**3


def dipolar_secular_en(
    distance_m: float | FloatArray,
    gamma_n_hz_per_t: float | FloatArray,
    theta_rad: float | FloatArray = np.pi / 2,
    g_e: float | FloatArray = FREE_ELECTRON_G,
) -> FloatArray:
    """Secular electron-nucleus point-dipole coupling (Hz):
    (mu0/4pi) g_e muB (gamma_n/2pi) (1 - 3cos^2 theta) / r^3 (magnitude convention)."""
    r = np.asarray(distance_m, dtype=float)
    angular = 1.0 - 3.0 * np.cos(np.asarray(theta_rad, dtype=float)) ** 2
    return (
        VACUUM_PERMEABILITY
        / (4.0 * np.pi)
        * np.asarray(g_e)
        * BOHR_MAGNETON
        * np.asarray(gamma_n_hz_per_t, dtype=float)
        * angular
        / r**3
    )
