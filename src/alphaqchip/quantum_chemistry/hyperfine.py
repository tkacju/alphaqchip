"""Isotropic hyperfine (Fermi-contact) couplings from open-shell DFT (PySCF).

A_iso = (2/3) mu0 g_e muB gamma_N h_bar rho_s(R_N) / (2 S h)

with rho_s = rho_alpha - rho_beta the spin density at the nucleus (unrestricted
Kohn-Sham), gamma_N the nuclear gyromagnetic ratio (isotope table) and S the
total spin. Core polarisation carries the contact density of atoms whose
unpaired electrons sit in p orbitals (atomic nitrogen, N@C60), so the nucleus
needs a core-valence basis (cc-pCVTZ). Fidelity F3 (DFT); the functional and
basis are recorded with every result.

The open-shell SCF of an endohedral fullerene starts from a fragment guess (the
closed-shell cage density plus the free-atom density, block-diagonal) as in
``scripts/nc60_pyscf_pilot.py``.
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy import constants

ANGSTROM_TO_BOHR = 1.0 / 0.529177210903
BOHR_M = constants.physical_constants["Bohr radius"][0]
G_ELECTRON = 2.00231930436

# Measured references (MHz). Free 14N atom, 4S3/2: A = 10 450 929.12(10) Hz, "Precision
# measurement of the hyperfine structure and gJ factor of atomic nitrogen 14", Phys.
# Rev. A (1977). N@C60: 15.8 MHz (0.565 mT), Zhang et al., Chem. Phys. Lett. (2006),
# arXiv:physics/0609090; Toth et al., PRB 77, 214409 (2008).
A_14N_ATOM_MHZ = 10.45092912
A_14N_C60_MHZ = 15.8


def calibrated_mhz(
    molecule_mhz: float, atom_mhz: float, atom_measured_mhz: float = A_14N_ATOM_MHZ
) -> float:
    """Molecular A_iso scaled by the free atom's measured / computed ratio.

    Both computed values must come from the same functional and nuclear basis: the
    ratio (the enhancement by the environment) is what DFT predicts better than the
    absolute core-polarisation density.
    """
    return molecule_mhz / atom_mhz * atom_measured_mhz


@dataclass(frozen=True)
class HyperfineResult:
    a_iso_mhz: float
    spin_density_au: float  # rho_s at the nucleus, bohr^-3
    total_spin: float
    method: str
    energy_hartree: float
    converged: bool
    seconds: float

    def to_dict(self) -> dict[str, Any]:
        return self.__dict__.copy()


def fermi_contact_mhz(spin_density_au: float, gamma_hz_per_t: float, total_spin: float) -> float:
    """A_iso (MHz) from the spin density at the nucleus (bohr^-3)."""
    rho = spin_density_au / BOHR_M**3  # m^-3
    gamma_rad = 2.0 * np.pi * gamma_hz_per_t
    energy = (
        (2.0 / 3.0)
        * constants.mu_0
        * G_ELECTRON
        * constants.physical_constants["Bohr magneton"][0]
        * gamma_rad
        * constants.hbar
        * rho
        / (2.0 * total_spin)
    )
    return float(energy / constants.h / 1e6)


def spin_density_at(
    mol: Any, dm_alpha: np.ndarray, dm_beta: np.ndarray, point_bohr: np.ndarray
) -> float:
    ao = mol.eval_gto("GTOval", np.asarray(point_bohr, dtype=float).reshape(1, 3))
    return float((ao @ (dm_alpha - dm_beta) @ ao.T)[0, 0])


def uks_hyperfine(
    atoms: list[tuple[str, tuple[float, float, float]]],
    *,
    nucleus: int,
    gamma_hz_per_t: float,
    spin: int,
    basis: dict[str, str] | str,
    xc: str = "b3lyp",
    charge: int = 0,
    guess_dm: tuple[np.ndarray, np.ndarray] | None = None,
    density_fit: bool = True,
    max_memory: int = 4000,
    conv_tol: float = 1e-8,
    verbose: int = 0,
) -> tuple[HyperfineResult, Any]:
    """Unrestricted Kohn-Sham SCF and the Fermi-contact coupling of atom ``nucleus``.

    ``atoms`` in angstrom; ``spin`` = 2S (number of unpaired electrons).
    Returns the result and the converged density matrices (for reuse as a guess).
    """
    from pyscf import dft, gto

    start = time.perf_counter()
    mol = gto.M(
        atom=atoms, basis=basis, spin=spin, charge=charge, verbose=verbose, max_memory=max_memory
    )
    mf = dft.UKS(mol)
    mf.xc = xc
    mf.conv_tol = conv_tol
    mf.max_cycle = 150
    mf.level_shift = 0.2
    if density_fit:
        mf = mf.density_fit()
    energy = mf.kernel(dm0=None if guess_dm is None else np.asarray(guess_dm))
    if not mf.converged:  # second-order SCF as the fallback
        mf = mf.newton()
        energy = mf.kernel(dm0=mf.make_rdm1())
    dm_a, dm_b = mf.make_rdm1()
    point = np.asarray(atoms[nucleus][1], dtype=float) * ANGSTROM_TO_BOHR
    rho = spin_density_at(mol, dm_a, dm_b, point)
    s = spin / 2.0
    basis_text = (
        basis if isinstance(basis, str) else ", ".join(f"{k}: {v}" for k, v in basis.items())
    )
    fit = ", density fitting" if density_fit else ""
    result = HyperfineResult(
        a_iso_mhz=fermi_contact_mhz(rho, gamma_hz_per_t, s),
        spin_density_au=rho,
        total_spin=s,
        method=f"UKS {xc.upper()}, {basis_text}{fit} (PySCF)",
        energy_hartree=float(energy),
        converged=bool(mf.converged),
        seconds=time.perf_counter() - start,
    )
    return result, (dm_a, dm_b)
