"""Per-round flip statistics of S = 1/2, 1 and 3/2 spins (alphaqchip.spin.flip_statistics)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from alphaqchip.spin import device_sim as ds
from alphaqchip.spin import flip_statistics as fs
from alphaqchip.spin.noise import pauli_twirled_idle

T, T1 = 0.773e-6, 167.5e-6


def test_spin_half_lattice_sum_is_the_strict_model() -> None:
    """The strict pipeline's neighbour flips: q * sum <sin^2(pi J t u / 2)> over 6 shells."""
    j = 6.5e6
    q = -math.expm1(-T / (2 * T1))
    direct = 0.0
    for m in range(-6, 7):
        for n in range(-6, 7):
            if m or n:
                x = math.pi * j * T / (m * m + n * n) ** 1.5
                direct += 0.5 * (1.0 - np.sinc(x / np.pi))
    stats = fs.spin_half(T, T1, 0.1e-3)
    assert fs.lattice_dephasing(stats, j, T) == pytest.approx(q * direct, rel=1e-12)


def test_kick_error_limits() -> None:
    assert fs.kick_error(0.0, 1) == 0.0
    assert fs.kick_error(1e-3, 1) == pytest.approx((1e-3) ** 2 / 12.0, rel=1e-4)
    assert fs.kick_error(1e-3, 2) == pytest.approx(4.0 * fs.kick_error(1e-3, 1), rel=1e-4)
    assert fs.kick_error(1e4, 1) == pytest.approx(0.5, abs=1e-3)


def test_s32_statistics_follow_the_rank2_selection_rules() -> None:
    relax = ds.NC60Relaxation(T1, 0.0)
    outer = fs.multiplet(T, relax, ds.OUTER)
    cats = {(k, kind): q for k, kind, q in outer.categories}
    # outer {3/2, 1/2}: half the jumps stay inside (|dm| = 1), half leak with |dm| = 2
    assert cats[(1, "flip")] == pytest.approx(cats[(2, "leak")], rel=1e-9)
    assert cats[(1, "leak")] == cats[(2, "flip")] == 0.0
    inner = fs.multiplet(T, relax, ds.INNER)
    assert inner.flips == 0.0  # no rank-2 jump connects +1/2 and -1/2
    assert inner.leak == pytest.approx(inner.events, rel=0.01)
    # twice the jump events of a spin-1/2 with the same T1
    assert inner.events == pytest.approx(2.0 * fs.spin_half(T, T1, T1).events, rel=0.01)


def test_spin_one_pumped_partner_jumps_at_two_thirds_over_t1() -> None:
    stats = fs.spin_one(T, 149e-6, 23e-6, pumped=True)
    assert stats.events == pytest.approx(2.0 * T / (3.0 * 149e-6), rel=0.01)
    assert stats.leak == 0.0


def test_encoded_channel_of_a_two_level_spin_is_the_twirled_idle() -> None:
    """Lindblad amplitude + phase damping of a two-level system, twirled = pauli_twirled_idle."""
    t1, t2, t = 1.0, 0.8, 0.01
    gamma = 1.0 / (2.0 * t1)  # up and down rates, infinite temperature: 1/T1 = 2 gamma
    rate_phi = 1.0 / t2 - 1.0 / (2.0 * t1)  # pure dephasing part of 1/T2
    up = np.array([[0, 1], [0, 0]], dtype=complex)
    # c sigma_z decays the coherence at 2 c^2
    ops = [
        math.sqrt(gamma) * up,
        math.sqrt(gamma) * up.T,
        math.sqrt(rate_phi / 2.0) * np.diag([1.0, -1.0]).astype(complex),
    ]
    px, py, pz, leak = fs.encoded_channel(ops, 2, (0, 1), t)
    ref = [float(v) for v in pauli_twirled_idle(t, t1, t2)]
    assert leak == pytest.approx(0.0, abs=1e-12)
    assert [px, py, pz] == pytest.approx(ref, rel=1e-3)


def test_idle_channel_adds_leakage_as_depolarising() -> None:
    stats = fs.FlipStats("test", ((1, "leak", 0.004),), (0.001, 0.001, 0.002), 0.004)
    total, split = fs.idle_channel(stats, [])
    assert total == pytest.approx(0.004 + 0.003, rel=1e-12)
    assert split[0] == pytest.approx((0.001 + 0.001) / total)


def test_cross_dephasing_counts_the_own_partner_apart() -> None:
    stats = fs.spin_one(T, 149e-6, 23e-6, pumped=True)
    own, others = fs.cross_dephasing(stats, 22.9e6, 1.655, 2.0, T)
    assert own == pytest.approx(0.5 * stats.events, rel=0.05)  # fast telegraph: 1/2 per jump
    assert 0.0 < others < 3.0 * stats.events
