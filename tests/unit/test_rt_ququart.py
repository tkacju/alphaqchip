"""Tests for the room-temperature ququart study (realphys.ququart, ququart_nv, ququart_pair)."""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from alphaqchip.realphys import ququart as q
from alphaqchip.realphys import ququart_nv as nv
from alphaqchip.realphys import ququart_pair as qp
from alphaqchip.realphys.island_swap import Eigen, Molecule, spin_ops


def test_orientation_model_reduces_to_validated_island_model() -> None:
    b0 = q.field_for()
    old = np.linalg.eigvalsh(Molecule(isotope="14N", b0_t=b0, g=q.G_MEAS).h0())
    new = np.linalg.eigvalsh(q.Quartet(b0_t=b0, theta=0.0).h0())
    assert np.max(np.abs(old - new)) < 1.0  # Hz


def test_endor_lines_reproduce_the_measured_values() -> None:
    eg = Eigen(q.Quartet(b0_t=0.3441, theta=0.0))
    nmr = [ln for ln in q.lines(eg, 1e-9, 1e5) if ln.kind == "nmr" and ln.rf > 1e6]
    measured = {0.5: 6.8, -0.5: 9.0, 1.5: 22.8, -1.5: 24.9}
    for ln in nmr:
        assert abs(ln.f_hz / 1e6 - measured[ln.ms[0]]) < 0.15


def test_zfs_turns_global_rotations_into_su4() -> None:
    assert q.four_level_algebra(17.17e6, 0.3e6) == 15  # su(4)
    assert q.four_level_algebra(0.0, 0.3e6) == 3  # su(2): spin rotations only


def test_twelve_level_algebra_microwave_only_vs_rf() -> None:
    res = q.control_sets(Eigen(q.Quartet(b0_t=q.field_for(), theta=math.radians(20))))
    assert res["microwave, allowed lines only"]["lie_dimension"] == 48  # 3 x su(4) + phases
    assert res["microwave + rf (ENDOR) lines"]["lie_dimension"] == 144  # u(12)


def test_rank2_relaxation_has_no_direct_central_path() -> None:
    w = q.rate_matrix("rank2")
    assert w[1, 2] == 0.0 and w[2, 1] == 0.0
    assert w[0, 1] > 0 and w[0, 2] > 0


def test_measured_order_scaling_is_close_to_one() -> None:
    s = q.order_scaling()
    assert 0.95 < s["alpha_from_DQ"] < 1.2
    assert 0.95 < s["alpha_from_TQ"] < 1.2


def test_ideal_pumping_reaches_the_reverse_pumping_limit() -> None:
    g = {3: 4e5, 2: 5e5, 1: 4e5}
    spec = nv.PumpSpec(p0=0.85, t1_s=1e9, t2star_f_s=1e9, t2star_a_s=1e9, t2_f_s=1e9,
                       t2_a_s=1e9, t_int_s=None)
    # one t_int for all steps: use per-step pi times by running steps with their own g
    res = nv.pump(spec, g, rounds=400)
    ideal = nv.ideal_steady_state(0.85)
    assert np.allclose(res["populations_steady"], ideal, atol=2e-3)


@pytest.mark.parametrize(("j", "mi"), [(3, 0.0), (2, 1.0), (1, -1.0)])
def test_exact_36_level_dynamics_confirm_the_pumping_exchange(j: int, mi: float) -> None:
    """Full NV (3) x fullerene (12) Hamiltonian at the matching field, propagated exactly:
    |j, m_I>|0> must go to |j-1, m_I>|-1> after 1/(4g) for every pumping step."""
    h = nv.Hybrid()
    b = h.matching_field(j, mi)
    g = h.couplings(b, j, mi)["pump_hz"]
    mol = q.Quartet(b0_t=b, theta=h.theta_f)
    o = mol.ops()
    hf = mol.h0()
    ha = nv.nv_h0(b).astype(complex)
    sz, sx, sy = spin_ops(1.0)
    s_f = [o["Sx"], o["Sy"], o["Sz"]]
    s_a = [sx, sy, sz]
    n = nv.unit(h.theta_r, h.phi_r)
    t = np.eye(3) - 3 * np.outer(n, n)
    jdip = nv.dipolar_j_hz(h.r_nm)
    hdd = sum(jdip * t[a, c] * np.kron(s_f[a], s_a[c])
              for a, c in itertools.product(range(3), range(3)))
    htot = np.kron(hf, np.eye(3)) + np.kron(np.eye(12), ha) + hdd
    eg = Eigen(mol)
    start = np.kron(eg.v[:, eg.index(j - 1.5, mi)], np.eye(3)[nv.NV_INDEX[0]])
    goal = np.kron(eg.v[:, eg.index(j - 2.5, mi)], np.eye(3)[nv.NV_INDEX[-1]])
    w, v = np.linalg.eigh(htot)
    psi = v @ (np.exp(-2j * np.pi * w / (4 * g)) * (v.conj().T @ start))
    assert abs(goal.conj() @ psi) ** 2 > 0.995


def test_ising_reference_is_exact_and_flip_flops_break_alike_pairs() -> None:
    b0 = q.field_for()
    th = math.radians(20)
    far = qp.ising_gate(b0, (th, 1.0), (th, -1.0), 10.0, math.pi / 2)
    same = qp.ising_gate(b0, (th, 1.0), (th, 1.0), 5.0, math.pi / 2)
    assert far["infidelity_ising_reference"] < 1e-8
    assert far["infidelity_exact"] < 1e-3
    assert same["infidelity_exact"] > 0.3


@pytest.mark.parametrize("p0", [0.4, 0.7, 0.95])
def test_phi4_fidelity_equals_p0_squared_for_ideal_gates(p0: float) -> None:
    r = qp.prepare_phi4(qp.diagonal_ququart(p0), qp.diagonal_ququart(p0), qp.cz4(), 0.0,
                        np.inf, np.inf)
    assert r["F"] == pytest.approx(p0**2, abs=1e-12)


def test_thermal_room_temperature_pair_is_inside_the_separable_ball() -> None:
    p = qp.thermal_ququart()
    rho = np.kron(np.diag(p), np.diag(p)).astype(np.complex128)
    d0 = qp.hs_distance_to_mixed(rho)
    assert d0 < qp.SEPARABLE_RADIUS_16 / 50
    rng = np.random.default_rng(1)
    z = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
    u, _ = np.linalg.qr(z)
    assert qp.hs_distance_to_mixed(u @ rho @ u.conj().T) == pytest.approx(d0, rel=1e-9)


def test_confusion_matrix_is_stochastic_and_perfect_components_are_identity() -> None:
    c = nv.confusion_matrix(nv.ReadoutSpec())
    assert np.allclose(c.sum(axis=0), 1.0)
    perfect = nv.ReadoutSpec(nv_prep_error=0.0, t2_nv_s=1e9, inversion_error=0.0,
                             write_s=0.0, write_error=0.0, nuclear_readout_fidelity=1.0,
                             t1_s=1e9)
    assert np.allclose(nv.confusion_matrix(perfect), np.eye(4), atol=1e-6)


def test_clock_transitions_are_confined_to_low_field() -> None:
    cts = [c for c in q.clock_transitions(math.radians(20), b_max=60e-3, step=0.02e-3)
           if c["f_MHz"] > 1.0]
    assert cts
    assert max(c["B_mT"] for c in cts) < 3.0
