"""Phase III regression tests: the explicit optical channel, protected pairs, lattice orbits,
encoded gates, the pair QEC sampler and the N@C60 leakage-repair operation.

These tests establish implementation consistency (analytical limits, independent methods,
complete positivity, leakage bookkeeping, fixed regressions), not experimental validity.
"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

from alphaqchip.phase2.leakage import LeakageParams, leaky_memory
from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nc60_lru as lru
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase3 import pair_control as pc
from alphaqchip.phase3.pair_qec import PairQECParams, evaluate, five_qubit_lower_bound
from alphaqchip.spin.nv_photophysics import OpticalCycle, readout_coherence

AXIAL = ((0, 0, 0), (0, 0, 0))


def _axial(a_zz: float, z: float = 1.0) -> o.Nucleus:
    return o.Nucleus((0.0, 0.0, z), tensor=(*AXIAL, (0.0, 0.0, a_zz)))


# ----------------------------------------------------------------------------- optics
def test_nv_minus_fraction_is_enforced() -> None:
    assert o.nv_minus_fraction(o.ChargeCycle(excitation=3e7)) == pytest.approx(0.753, abs=1e-6)


def test_channel_is_cptp() -> None:
    """Choi matrix of the averaged channel: Hermitian, PSD, trace preserving."""
    nuc = [o.Nucleus((0.3, 0.2, 0.8)), o.Nucleus((-0.4, 0.5, 0.6))]
    cyc = o.ChargeCycle(excitation=5e7)
    hs = o.level_hamiltonians(nuc, o.Field(0.2), cyc)
    prop = o.block_propagator(cyc, hs, o.ReadoutBlock(repetitions=5, t_laser=1e-6,
                                                     t_wait=0.5e-6, t_mw=1e-6))
    chan = o.nuclear_channel(prop, 4, o.ground_start())
    d = 4
    choi = np.zeros((d * d, d * d), dtype=complex)
    for i in range(d):
        for j in range(d):
            e = np.zeros((d, d), dtype=complex)
            e[i, j] = 1.0
            choi += np.kron(e, o.apply(chan, e))
    assert np.allclose(choi, choi.conj().T, atol=1e-10)
    assert np.min(np.linalg.eigvalsh(choi)) > -1e-9
    for k in range(d):
        rho = np.zeros((d, d), dtype=complex)
        rho[k, k] = 1.0
        assert np.trace(o.apply(chan, rho)).real == pytest.approx(1.0, abs=1e-10)


def test_scalar_limit_reproduces_phase2() -> None:
    """A_perp = 0, no charge cycle, no relaxation: a pair's logical coherence equals the
    scalar characteristic function at A1 - A2 (Phase II) to within the ms = +1 separation."""
    cyc = o.ChargeCycle(excitation=5e7, sigma_ion=0.0, sigma_rec=1.0, t1=0.0)
    blk = o.ReadoutBlock(repetitions=50, t_laser=1e-6, t_wait=0.0, t_mw=0.0)
    r = o.readout_memory([_axial(20e3), _axial(14e3, -1.0)], o.Field(0.5), cyc, blk, 1,
                         include_nn=False)
    old = abs(readout_coherence(OpticalCycle(excitation=5e7), 6e3, 50, 1e-6, True))
    assert r["flip"]["coherence"] == pytest.approx(old, abs=2e-3)


def test_symmetric_axial_pair_is_exactly_protected() -> None:
    """Equal A_zz and no A_perp: the code space is decoherence-free under any readout."""
    cyc = o.ChargeCycle(excitation=5e7)
    blk = o.ReadoutBlock(repetitions=100, t_laser=1e-6, t_wait=0.5e-6, t_mw=1e-6)
    r = o.readout_memory([_axial(20e3), _axial(20e3, -1.0)], o.Field(0.5), cyc, blk, 1,
                         include_nn=False)
    assert r["flip"]["coherence"] == pytest.approx(1.0, abs=1e-9)
    assert r["flip"]["leakage"] == pytest.approx(0.0, abs=1e-12)


def test_dark_slow_jump_limit() -> None:
    """Laser off, strong A_zz: the nuclear coherence decays at the exit rate of mS = 0, 2 Omega
    (T2* = 1 / (2 Omega) = 1.5 T1 with T1 = 1/(3 Omega))."""
    t1 = 5e-3
    cyc = o.ChargeCycle(t1=t1)
    hs = o.level_hamiltonians([_axial(200e3)], o.Field(0.05), cyc)
    t = 2e-3
    prop = o.continuous_propagator(cyc, hs, t, laser=False)
    chan = o.nuclear_channel(prop, 2, o.ground_start())
    coh = o.single_metrics(chan)["coherence"]
    assert coh == pytest.approx(math.exp(-t / (1.5 * t1)), rel=2e-3)


def test_trajectories_agree_with_the_exact_generator() -> None:
    nuc = [o.Nucleus((0.0, 0.5, 0.7))]
    cyc = o.ChargeCycle(excitation=5e7)
    blk = o.ReadoutBlock(repetitions=5, t_laser=1e-6, t_wait=0.5e-6, t_mw=1e-6, flips=True)
    plus = 0.5 * np.ones((2, 2), dtype=complex)
    hs = o.level_hamiltonians(nuc, o.Field(0.2), cyc)
    exact = o.apply(o.nuclear_channel(o.block_propagator(cyc, hs, blk), 2, o.ground_start()),
                    plus)
    mc = o.trajectory_average(nuc, o.Field(0.2), cyc, blk, plus, trajectories=600, seed=5)
    assert 2 * abs(mc[0, 1]) == pytest.approx(2 * abs(exact[0, 1]), abs=0.03)


# ---------------------------------------------------------------------------- lattice
def test_c3v_orbits_have_equal_couplings() -> None:
    tab = lp.site_table(1.5, 0.7)
    sizes = set()
    for ob in lp.orbit_summary(tab):
        idx = ob["sites"]
        sizes.add(len(idx))
        assert np.ptp(tab.a_zz[idx]) < 1e-6
        assert np.ptp(tab.a_perp[idx]) < 1e-6
    assert sizes <= {1, 3, 6}
    assert lp.p_pair_in_orbit(6, 0.011) == pytest.approx(
        1 - 0.989**6 - 6 * 0.011 * 0.989**5, rel=1e-12)


# ---------------------------------------------------------------------------- gates
def _pair(b: float = 0.5) -> tuple[list[o.Nucleus], o.Field]:
    tab = lp.site_table(2.5, 0.7)
    ob = next(x for x in lp.orbit_summary(tab) if 5.5e3 < x["a_zz_hz"] < 6.5e3
              and 10e3 < x["a_perp_hz"] < 12e3 and x["size"] >= 3)
    return [o.Nucleus(tuple(tab.positions_nm[s])) for s in ob["sites"][:2]], o.Field(b)


def test_dd_unitary_is_unitary_and_ideal_control_error_is_zero() -> None:
    mem, fld = _pair()
    g = pc.design_pair_crot(mem, fld, order=1, resolution=1e-10, scan=201)
    u = pc.dd_unitary(mem, fld, g.tau, g.units, pc.Pulses(finite=True, rabi_hz=30e6,
                                                          timing_resolution=1e-10))
    assert np.allclose(u.conj().T @ u, np.eye(u.shape[0]), atol=1e-8)
    ce = pc.control_error(mem, fld, g, pc.Pulses(finite=False, timing_resolution=0.0))
    assert ce["process_infidelity"] == pytest.approx(0.0, abs=1e-10)


def test_joint_crot_rotates_both_members() -> None:
    mem, fld = _pair()
    g = pc.design_pair_crot(mem, fld, order=1, resolution=1e-10, scan=401)
    for theta in g.design["member_theta"]:
        assert theta == pytest.approx(math.pi, abs=0.05)


def test_rf_rotation_selectivity() -> None:
    mem, fld = _pair()
    far = [o.Nucleus((0.0, 0.0, 0.0), tensor=(*AXIAL, (0.0, 0.0, 40e3)))]
    r = pc.rf_rotation(mem, far, fld, math.pi / 2, 2e3)
    assert max(r["target_error"]) < 1e-9
    assert max(r["other_flip"]) < 1e-4


# ---------------------------------------------------------------------------- pair QEC
def test_pair_qec_noiseless_and_bounds() -> None:
    z = PairQECParams(0, 0, 0, 0, 0, 0, 0, 1e-3)
    assert evaluate(z, train=4000, test=4000)["eps_round"] == 0.0
    lo = five_qubit_lower_bound(5.36e-3, 3e3)["lower_bound_per_round"]
    hi = five_qubit_lower_bound(5.36e-3, 0.3e3)["lower_bound_per_round"]
    assert 0 < lo < hi < 1


# ------------------------------------------------------------------- N@C60 leakage repair
def test_lru_noise_free_detects_and_repairs() -> None:
    """Regression for the aliasing bug: the 34 MHz satellite pulses must be resolved."""
    cfg = lru.LRUConfig(flag="nv", spectator="none", sigma_flag_hz=0.0, sigma_mol_hz=0.0)
    r = lru.characterise(cfg, gh=1, steps=160)
    assert r["p_flag_given_leak"] > 0.999
    assert r["p_repaired"] > 0.999
    assert r["p_leak_induced"] < 1e-4
    assert r["qubit_fidelity"] > 0.9999


def test_nv_flag_reference_minus_one_shields_spectators() -> None:
    base = lru.LRUConfig(flag="nv", spectator="parked", sigma_flag_hz=0.0, sigma_mol_hz=0.0,
                         flag_widths=2.0, repair_widths=2.0)
    naive = lru.characterise(base, gh=1, steps=160)
    shield = lru.characterise(replace(base, nv_reference=-1.0), gh=1, steps=160)
    assert naive["p_leak_induced"] > 3e-3
    assert shield["p_leak_induced"] < 1e-3


def test_leakage_round_injection() -> None:
    from alphaqchip.arch.qec_sim import NoiseParams

    n = NoiseParams(p2_depol=1e-3, p2_dephase=1e-3, p1=1e-4, data_z=1e-3, data_x=1e-4,
                    data_depol=1e-4, p_meas=1e-3, p_init=1e-3, p_zz=1e-4)
    none = leaky_memory(n, LeakageParams(0.0, 0.0, 0.0), 3, 3, 128, seed=1)
    some = leaky_memory(n, LeakageParams(0.0, 0.0, 0.0, p_leak_round=0.05), 3, 3, 128, seed=1)
    assert none["mean_leaked_fraction"] == 0.0
    assert some["mean_leaked_fraction"] > 0.01
