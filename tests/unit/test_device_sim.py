"""Exact multi-level spin dynamics of the N@C60 cell (alphaqchip.spin.device_sim)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.linalg import expm

from alphaqchip.spin import device_sim as ds
from alphaqchip.spin.hamiltonian import spin_operators


def _molecule(zfs: float, enc: ds.Encoding) -> ds.Cluster:
    """S = 3/2 molecule in the frame of its selected transition."""
    return ds.Cluster((ds.Site(1.5, offset_hz=-zfs * (2 * enc[1] + 1), zfs_hz=zfs),))


def test_transition_elements_and_levels() -> None:
    assert ds.transition_element(1.5, 0.5) == pytest.approx(math.sqrt(3.0))
    assert ds.transition_element(1.5, -0.5) == pytest.approx(2.0)
    assert ds.transition_element(1.0, -1.0) == pytest.approx(math.sqrt(2.0))
    assert ds.level_index(1.5, 1.5) == 0 and ds.level_index(1.5, -1.5) == 3
    with pytest.raises(ValueError, match="no level"):
        ds.level_index(1.5, 1.0)


def test_spin_half_pi_pulse_is_exact() -> None:
    cl = ds.Cluster((ds.Site(0.5),))
    u = ds.run(cl, [ds.Pulse(0, -0.5, math.pi, 0.0, 80e-9, "square")])
    sc = ds.score(u, cl.encoded_basis([(0.5, -0.5)]), ds.rotation(math.pi, 0.0))
    assert sc.infidelity < 1e-10


@pytest.mark.parametrize("shape", ["square", "gaussian"])
def test_pulse_on_degenerate_spin_3_2_rotates_the_whole_spin(shape: str) -> None:
    """With no splitting the drive commutes with itself: U = exp(-i alpha Sx), alpha set by
    the area, whatever the shape (independent check of the propagator)."""
    theta = math.pi / 2  # on the inner transition, Rabi factor 2
    cl = _molecule(0.0, ds.INNER)
    u = ds.run(cl, [ds.Pulse(0, -0.5, theta, 0.0, 80e-9, shape)])
    sx = spin_operators(1.5)[0]
    assert np.allclose(u, expm(-1j * (theta / 2.0) * sx), atol=1e-9)


def test_degenerate_spin_3_2_cannot_hold_a_two_level_qubit() -> None:
    """Without a static splitting every encoding leaks under a qubit pulse."""
    for enc in (ds.INNER, ds.OUTER):
        cl = _molecule(0.0, enc)
        u = ds.run(cl, [ds.Pulse(0, enc[1], math.pi / 2, 0.0, 80e-9, "gaussian")])
        sc = ds.score(u, cl.encoded_basis([enc]), ds.rotation(math.pi / 2, 0.0))
        assert sc.leakage > 0.25
        assert sc.infidelity > 0.25


def test_a_large_splitting_restores_selective_control() -> None:
    for enc in (ds.INNER, ds.OUTER):
        cl = _molecule(200e6, enc)
        u = ds.run(cl, [ds.Pulse(0, enc[1], math.pi / 2, 0.0, 80e-9, "gaussian")])
        sc = ds.score(u, cl.encoded_basis([enc]), ds.rotation(math.pi / 2, 0.0))
        assert sc.infidelity < 1e-6


def test_cz_by_free_evolution_in_the_spin_half_limit() -> None:
    j = 6.5e6
    cl = ds.Cluster((ds.Site(0.5, 0.5e9), ds.Site(0.5, -0.5e9)), ((0, 1, j),))
    u = ds.free_evolution(cl.static(), 1.0 / (2.0 * j))
    sc = ds.score(u, cl.encoded_basis([(0.5, -0.5), (0.5, -0.5)]), ds.CZ)
    assert sc.infidelity < 1e-4


@pytest.mark.parametrize(
    ("spin", "enc", "m2"), [(0.5, (0.5, -0.5), 1.0), (1.5, ds.INNER, 4.0), (1.5, ds.OUTER, 3.0)]
)
def test_flip_flop_matrix_elements_scale_with_the_spin(
    spin: float, enc: ds.Encoding, m2: float
) -> None:
    """|01> <-> |10> exchange: coupling g = J M^2 / 4 (M: transition element), detuned by
    Delta; the largest transfer over time is 4 g^2 / (Delta^2 + 4 g^2)."""
    j, delta = 6.5e6, 65e6
    zfs = 0.0 if spin == 0.5 else 2e9  # isolate the encoded pair
    cl = ds.Cluster((ds.Site(spin, delta / 2, zfs), ds.Site(spin, -delta / 2, zfs)), ((0, 1, j),))
    v = cl.encoded_basis([enc, enc])
    g = j * m2 / 4.0
    period = 1.0 / math.sqrt(delta**2 + 4 * g**2)
    ts = np.linspace(0.0, period, 801)
    transfer = [abs((v.conj().T @ ds.free_evolution(cl.static(), t) @ v)[2, 1]) ** 2 for t in ts]
    assert max(transfer) == pytest.approx(4 * g**2 / (delta**2 + 4 * g**2), rel=2e-3)


@pytest.mark.parametrize("f1", [0.0, 0.1, 0.2])
def test_relaxation_model_reproduces_the_measured_ratios(f1: float) -> None:
    """Morton et al. 2006: T2(inner) = (2/3) T1, T2(outer) = (2/3) T2(inner), T1 from <Sz>."""
    t1 = 1.0
    lv = ds.liouvillian(np.zeros((4, 4), dtype=complex), ds.NC60Relaxation(t1, f1).operators())
    sz = spin_operators(1.5)[2]
    t = 1e-3

    def evolve(rho: np.ndarray) -> np.ndarray:
        return (expm(lv * t) @ rho.reshape(-1, order="F")).reshape(4, 4, order="F")

    rho0 = np.diag([1.0, 0.0, 0.0, 0.0]).astype(complex)
    assert -math.log(np.real(np.trace(sz @ evolve(rho0))) / 1.5) / t == pytest.approx(1.0, rel=1e-6)
    for (i, k), rate in (((1, 2), 1.5), ((0, 1), 2.25)):
        rho = np.zeros((4, 4), dtype=complex)
        rho[i, k] = 1.0
        assert -math.log(abs(evolve(rho)[i, k])) / t == pytest.approx(rate, rel=2e-3)


def test_relaxation_model_rejects_rank1_fractions_the_data_exclude() -> None:
    with pytest.raises(ValueError, match="f_rank1"):
        ds.NC60Relaxation(1.0, 0.3)


def test_rank2_relaxation_never_flips_the_central_transition() -> None:
    w = ds.NC60Relaxation(1.0, 0.0).jump_rates()
    assert w[1, 2] == pytest.approx(0.0, abs=1e-12)  # +1/2 -> -1/2
    assert w[0, 1] == pytest.approx(0.5) and w[0, 2] == pytest.approx(0.5)


def test_channel_score_matches_the_unitary_score() -> None:
    cl = _molecule(20e6, ds.INNER)
    segs = [ds.Pulse(0, -0.5, math.pi / 2, 0.0, 40e-9, "gaussian")]
    u = ds.run(cl, segs, dt=0.5e-9)
    basis = cl.encoded_basis([ds.INNER])
    target = ds.rotation(math.pi / 2, 0.0)
    unitary = ds.score(u, basis, target)
    channel = ds.channel_score(
        ds.run_open(cl, segs, [], dt=0.5e-9), basis, target, unitary.z_params
    )
    assert channel.infidelity == pytest.approx(unitary.infidelity, rel=1e-6, abs=1e-12)
    assert channel.leakage == pytest.approx(unitary.leakage, rel=1e-6, abs=1e-12)


def test_s1_partner_model_rates() -> None:
    t1, t2 = 1.0, 0.2
    ops = ds.s1_collapse_operators(t1, t2, 0, [3])
    lv = ds.liouvillian(np.zeros((3, 3), dtype=complex), ops)
    t = 1e-4
    prop = expm(lv * t)
    rho = np.diag([0.0, 1.0, 0.0]).astype(complex)  # m = 0
    out = (prop @ rho.reshape(-1, order="F")).reshape(3, 3, order="F")
    # the population of m = 0 relaxes towards 1/3 at rate 1/T1
    assert -math.log((np.real(out[1, 1]) - 1 / 3) / (2 / 3)) / t == pytest.approx(
        1.0 / t1, rel=1e-3
    )
    coh = np.zeros((3, 3), dtype=complex)
    coh[1, 2] = 1.0  # 0 <-> -1
    out = (prop @ coh.reshape(-1, order="F")).reshape(3, 3, order="F")
    assert -math.log(abs(out[1, 2])) / t == pytest.approx(1.0 / t2, rel=1e-3)


def test_ideal_full_space_operation() -> None:
    cl = ds.Cluster((ds.Site(0.5), ds.Site(0.5)))
    u = ds.run(cl, [ds.Ideal(ds.SWAP)])
    assert np.allclose(u, ds.SWAP)


def test_relaxation_with_t2_far_below_t1_stays_physical() -> None:
    """N@C60-C9H8O at room temperature: T2 = 7.63 us, T1 = 174 us (ratio 0.044). The rank-1
    fraction is a fraction (<= 1); the missing coherence is pure S_z dephasing."""
    from alphaqchip.spin.device_sim import NC60Relaxation

    r = NC60Relaxation(t1=174e-6, f_rank1=1.0, inner_ratio=7.63 / 174.0)
    assert r.max_rank1 == 1.0
    assert r.gamma2 >= 0.0 and r.gamma_phi > 0.0 and r.gamma0 > 0.0
    assert len(r.operators()) >= 5
    assert NC60Relaxation(t1=1.0).max_rank1 == pytest.approx(0.2)
