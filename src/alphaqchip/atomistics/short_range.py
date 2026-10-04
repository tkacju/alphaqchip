"""Ziegler-Biersack-Littmark (ZBL) universal repulsive potential and blending.

High-energy implantation trajectories reach interatomic distances far below
those present in typical training data; an unconstrained ML potential can then
be arbitrarily wrong (even attractive). The standard remedy is to blend the ML
energy with a screened-Coulomb ZBL pair term at short range::

    E(r) = S(r) E_ZBL(r) + (1 - S(r)) E_ML(r),   S = 1 for r <= r_in, 0 for r >= r_out

ZBL universal screening function (Ziegler, Biersack & Littmark, "The Stopping
and Range of Ions in Solids", 1985)::

    V(r) = Z1 Z2 e^2 / (4 pi eps0 r) * phi(r / a),  a = 0.8854 a0 / (Z1^0.23 + Z2^0.23)
    phi(x) = 0.1818 e^{-3.2 x} + 0.5099 e^{-0.9423 x} + 0.2802 e^{-0.4029 x} + 0.02817 e^{-0.2016 x}

NequIP and MACE both offer ZBL-type pair terms in recent versions; the option
names differ between versions, so this module is the framework's own
reference implementation for tests and for checking a trained model's short
range behaviour.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from alphaqchip.core.constants import (
    BOHR_RADIUS,
    ELECTRON_VOLT,
    ELEMENTARY_CHARGE,
    VACUUM_PERMITTIVITY,
)

FloatArray = npt.NDArray[np.float64]

_ZBL_C = np.array([0.1818, 0.5099, 0.2802, 0.02817])
_ZBL_D = np.array([3.2, 0.9423, 0.4029, 0.2016])
#: e^2 / (4 pi eps0) in eV * Angstrom (about 14.40).
COULOMB_EV_ANGSTROM = (
    ELEMENTARY_CHARGE**2 / (4 * np.pi * VACUUM_PERMITTIVITY) / ELECTRON_VOLT * 1e10
)


def zbl_screening_length(z1: int, z2: int) -> float:
    """Screening length a in Angstrom."""
    return 0.8854 * BOHR_RADIUS * 1e10 / (z1**0.23 + z2**0.23)


def zbl_phi(x: FloatArray | float) -> FloatArray:
    x = np.asarray(x, dtype=float)
    return np.sum(_ZBL_C[:, None] * np.exp(-_ZBL_D[:, None] * x.reshape(1, -1)), axis=0).reshape(
        x.shape
    )


def zbl_energy(r_angstrom: FloatArray | float, z1: int, z2: int) -> FloatArray:
    """ZBL pair energy in eV at separation r (Angstrom)."""
    r = np.asarray(r_angstrom, dtype=float)
    if np.any(r <= 0):
        raise ValueError("separation must be positive")
    return COULOMB_EV_ANGSTROM * z1 * z2 / r * zbl_phi(r / zbl_screening_length(z1, z2))


def smooth_switch(r: FloatArray | float, r_inner: float, r_outer: float) -> FloatArray:
    """C2-continuous switch: 1 below r_inner, 0 above r_outer (quintic smoothstep)."""
    if not 0 < r_inner < r_outer:
        raise ValueError("need 0 < r_inner < r_outer")
    t = np.clip((np.asarray(r, dtype=float) - r_inner) / (r_outer - r_inner), 0.0, 1.0)
    return 1.0 - (10 * t**3 - 15 * t**4 + 6 * t**5)


def blended_pair_energy(
    r_angstrom: FloatArray | float,
    ml_energy: FloatArray | float,
    z1: int,
    z2: int,
    *,
    r_inner: float,
    r_outer: float,
) -> FloatArray:
    s = smooth_switch(r_angstrom, r_inner, r_outer)
    return s * zbl_energy(r_angstrom, z1, z2) + (1.0 - s) * np.asarray(ml_energy, dtype=float)


def zbl_comparison(
    distances_angstrom: list[float], dft_interaction_eV: list[float], z1: int, z2: int
) -> list[dict[str, float]]:
    """Rows of (r, DFT interaction, ZBL, ratio) for a DFT dimer curve."""
    rows = []
    for r, e in zip(distances_angstrom, dft_interaction_eV, strict=True):
        zbl = float(zbl_energy(r, z1, z2))
        rows.append({"r_angstrom": r, "dft_eV": e, "zbl_eV": zbl, "ratio": e / zbl})
    return rows


def zbl_valid_radius(rows: list[dict[str, float]], tolerance: float = 0.05) -> float | None:
    """Largest r such that DFT and ZBL agree within ``tolerance`` at every r' <= r."""
    valid = None
    for row in sorted(rows, key=lambda x: x["r_angstrom"]):
        if abs(row["ratio"] - 1.0) > tolerance:
            break
        valid = row["r_angstrom"]
    return valid
