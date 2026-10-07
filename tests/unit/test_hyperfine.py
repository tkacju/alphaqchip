"""Fermi-contact hyperfine coupling and its free-atom calibration."""

from __future__ import annotations

import numpy as np
import pytest

from alphaqchip.materials.isotopes import isotope
from alphaqchip.quantum_chemistry.hyperfine import (
    A_14N_ATOM_MHZ,
    calibrated_mhz,
    fermi_contact_mhz,
)


def test_fermi_contact_of_hydrogen_gives_the_21_cm_line():
    # 1s spin density at the proton: 1 / pi bohr^-3; measured splitting 1420.406 MHz
    # (the point-nucleus formula is 0.17 % high: reduced mass and QED corrections)
    a = fermi_contact_mhz(1.0 / np.pi, isotope("H", 1).gamma_hz_per_t, 0.5)
    assert a == pytest.approx(1420.406, rel=2e-3)


def test_contact_coupling_scales_with_spin_density_and_inverse_spin():
    gamma = isotope("N", 14).gamma_hz_per_t
    one = fermi_contact_mhz(0.1, gamma, 1.5)
    assert fermi_contact_mhz(0.2, gamma, 1.5) == pytest.approx(2 * one)
    assert fermi_contact_mhz(0.1, gamma, 0.5) == pytest.approx(3 * one)


def test_calibration_maps_the_computed_atom_to_the_measured_one():
    assert calibrated_mhz(7.0, 7.0) == pytest.approx(A_14N_ATOM_MHZ)
    # the environment's enhancement (molecule / atom, same method) is kept
    assert calibrated_mhz(16.5, 11.0) == pytest.approx(1.5 * A_14N_ATOM_MHZ)
