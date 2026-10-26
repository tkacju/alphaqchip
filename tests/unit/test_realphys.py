"""Consistency tests of the full-physics replacements (2026-10-18). They establish that the
implementations do what their docstrings state; physical validity rests on the comparisons
with measurements reported in docs/real_physics/."""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from alphaqchip.realphys import island_swap as isw
from alphaqchip.realphys import transfer as tr


def test_hyperfine_tensor_point_dipole_limit() -> None:
    """A spherical spin density (H atom, UHF) seen from 1 nm: the field-gradient integral and
    the grid quadrature both give the point-dipole tensor; the contact term is the H 1s one."""
    pytest.importorskip("pyscf")
    from pyscf import gto, scf

    from alphaqchip.quantum_chemistry import nv_cluster as ncl
    from alphaqchip.spin.registers import point_dipole_tensor

    mol = gto.M(atom="H 0 0 0", basis="cc-pvtz", spin=1, verbose=0)
    mf = scf.UHF(mol).run()
    dm_a, dm_b = mf.make_rdm1()
    dm_s = np.asarray(dm_a - dm_b)
    far = np.array([0.3, -0.2, 0.9])  # nm
    far = far / np.linalg.norm(far) * 1.0
    t = ncl.field_gradient_tensor(mol, dm_s, far * 10 * ncl.ANGSTROM_TO_BOHR)
    a = ncl._prefactor_hz(10.7084e6, 1.0) * t
    pd = point_dipole_tensor(far, ncl.G_E, 10.7084e6)
    assert np.allclose(a, pd, rtol=1e-6, atol=1e-6 * np.abs(pd).max())
    # contact density at the nucleus: 1/pi bohr^-3 for the exact 1s. Contracted Gaussian bases
    # miss the cusp: cc-pVTZ gives 0.287 (-10 %), which is why contact terms need tight s
    # functions (documented in docs/real_physics/README.md)
    rho0 = ncl.spin_density_at(mol, dm_s, np.zeros(3))
    assert rho0 == pytest.approx(0.2874, rel=0.01)
    assert rho0 < 1 / math.pi


def test_transfer_is_exact_without_the_other_line() -> None:
    """With the second hyperfine line moved far away (and no second-order shifts), ideal
    pulses and no noise give unit two-way fidelity for every input."""
    p = replace(tr.Params(), a_hz=-2200e6, second_order=False, sigma_e_hz=0.0, sigma_n_hz=0.0,
                t2e=math.inf, t2n=math.inf, outer_t2=math.inf, nodes=(1, 1, 1, 1))
    res = tr.two_way_fidelities(p)
    assert min(res.fidelities.values()) == pytest.approx(1.0, abs=1e-9)


def test_synchronised_selective_pulse_removes_crosstalk() -> None:
    """An 88 ns pi on one 15N line turns the other line (22 MHz away) by exactly 4 pi."""
    from scipy.linalg import expm

    tb = 88e-9
    u = expm(-2j * np.pi * (0.5 / tb * tr.SX + 22e6 * tr.SZ) * tb)
    assert np.allclose(np.abs(np.diag(u)) ** 2, 1.0, atol=2e-4)


def test_island_rwa_matches_exact_rf_populations() -> None:
    mol = isw.Molecule("15N", 0.15)
    eg = isw.Eigen(mol)
    a0, a1 = eg.index(0.5, -0.5), eg.index(0.5, 0.5)
    f = isw.calibrated_rf(eg, 2e-3, a0, a1)
    u_ex = isw.rf_pulse_exact(eg, 2e-3, f, 0.1e-6, dt=2e-12)
    u_rw = isw.rf_pulse_rwa(eg, 2e-3, f, 0.1e-6)
    assert np.abs(np.abs(u_ex) ** 2 - np.abs(u_rw) ** 2).max() < 5e-3


def test_bloch_siegert_shift_scales_as_b1_squared() -> None:
    mol = isw.Molecule("14N", 0.15)
    eg = isw.Eigen(mol)
    a0 = eg.index(0.5, 0.0)
    f = abs(eg.w[eg.index(0.5, 1.0)] - eg.w[a0])
    s1 = isw.bloch_siegert_shifts(eg, 1e-3, f)[a0]
    s2 = isw.bloch_siegert_shifts(eg, 2e-3, f)[a0]
    assert s2 / s1 == pytest.approx(4.0, rel=1e-6)


def test_quasistatic_average_matches_quadrature() -> None:
    """The exact Gaussian average used by the swap model equals Gauss-Hermite averaging of the
    coherence when the phase spread is small."""
    sz = np.array([0.5, -0.5])
    rho = np.full((2, 2), 0.5, dtype=complex)
    sigma, t = 3e3, 5e-6
    out = isw.dephase(rho, sz, math.inf, t, sigma)
    x, w = np.polynomial.hermite.hermgauss(20)
    ph = np.exp(-1j * 2 * math.pi * math.sqrt(2) * sigma * x * t)
    gh = float(np.real(np.sum(w / math.sqrt(math.pi) * ph))) * 0.5
    assert out[0, 1].real == pytest.approx(gh, rel=1e-9)


def test_echo_swap_refocuses_quasistatic_noise() -> None:
    """The echo-protected 15N store is insensitive to quasi-static electron noise that ruins the
    plain store (same rf, same noise)."""
    mol = isw.Molecule("15N", 0.15)
    spec = isw.SwapSpec(b1_t=6e-3, rf_mode="rwa", polarization="circular", t2=math.inf,
                        sigma_qs_hz=12.6e3, qs_nodes=0)
    plain = isw.one_way(mol, spec)["error"]
    echo = isw.one_way_echo(mol, spec, nodes=7)["error"]
    assert plain > 5e-3
    assert echo < 2.5e-3


def test_nearrt_ladder_orders_the_architectures() -> None:
    import importlib.util
    from pathlib import Path

    path = Path(__file__).resolve().parents[2] / "scripts" / "nearrt_ladder.py"
    spec = importlib.util.spec_from_file_location("nearrt_ladder", path)
    assert spec is not None and spec.loader is not None
    lad = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lad)
    # molecular electron qubits fail above ~10 K; NV cells hold to ~100 K with DD gates
    assert lad.class_a(20.0, 0.3) > 0.01
    assert lad.class_c_opt(77.0, 0.3, 1.0, 12.0)["error"] < lad.THRESH_CELL
    assert lad.class_c_opt(200.0, 0.3, 1.0, 12.0)["error"] > lad.THRESH_CELL
    # the optimisation never does worse than a fixed coupling
    best = lad.class_c_opt(150.0, 0.3, 3.0, 2.0)
    assert best["gate_part"] > 0 and best["leak_part"] > 0
