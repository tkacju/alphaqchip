"""Room-temperature NV slice: DD gates, the register noise model, the state-vector check and
the verification gate."""

from __future__ import annotations

import math

import numpy as np
import pytest

from alphaqchip.qec.nv_rt_register import (
    FIVE_QUBIT,
    PHASE_FLIP,
    NoiseSampler,
    NVRTParams,
    Readout,
    baseline_dark,
    baseline_illuminated,
    fit_rounds,
    ideal_register,
    init_populations,
    readout_phase_sd,
    rotated_surface_code,
    run_css,
    sample_records,
)
from alphaqchip.spin.nv_dd_gates import (
    conditional_angle,
    dd_unit,
    design_crot,
    larmor_hz,
    plus_one_error,
)
from alphaqchip.spin.nv_photophysics import OpticalCycle, readout_coherence

QUIET_READOUT = Readout("perfect", 0.0, 1, 1e-6)


def _commutes(a: str, b: str) -> bool:
    return sum(1 for x, y in zip(a, b, strict=True) if "I" not in (x, y) and x != y) % 2 == 0


def test_dd_branch_propagators_match_full_manifold_qutip() -> None:
    """The per-branch 2x2 propagators equal the electron-diagonal blocks of the full S = 1 (x)
    13C evolution built with QuTiP (independent construction)."""
    qt = pytest.importorskip("qutip")
    lar = larmor_hz(0.62)
    apar, aperp, tau, units = 5.34e3, 10.43e3, 37.65e-9, 25
    sz = qt.jmat(1, "z")
    h = (
        2
        * math.pi
        * (
            lar * qt.tensor(qt.qeye(3), qt.sigmaz() / 2)
            + qt.tensor(sz, apar * qt.sigmaz() / 2 + aperp * qt.sigmax() / 2)
        )
    )
    p = np.zeros((3, 3), complex)
    p[0, 0] = p[1, 2] = p[2, 1] = 1  # jmat order: +1, 0, -1; pi swaps 0 and -1
    pp = qt.tensor(qt.Qobj(p), qt.qeye(2))
    uo, um = (-1j * h * tau).expm(), (-1j * h * 2 * tau).expm()
    unit = (uo * pp * um * pp * uo).full()
    full = np.linalg.matrix_power(unit, units).reshape(3, 2, 3, 2)
    for branch, block in ((0, full[1, :, 1, :]), (-1, full[2, :, 2, :])):
        mine = np.linalg.matrix_power(dd_unit(apar, aperp, lar, tau, branch), units)
        assert abs(abs(np.trace(mine.conj().T @ block)) / 2 - 1) < 1e-10


def test_crot_reaches_a_conditional_pi_and_spectators_stay_small() -> None:
    lar = larmor_hz(0.161)
    g = design_crot(0, [5e3, 30e3], [5e3, 4e3], lar, order=1)
    assert g.target_error < 1e-5  # the optimiser trades a tiny angle error for less crosstalk
    assert g.duration * 5e3 == pytest.approx(math.pi / 4, rel=0.15)
    assert g.spectator_error[0] < 0.05


def test_plus_one_leakage_dephases_every_nucleus() -> None:
    lar = larmor_hz(0.62)
    errs = plus_one_error([5e3, 10e3, 20e3], [5e3, 5e3, 5e3], lar, 37.7e-9, 2000)
    assert np.all(errs > 0.05)


def test_conditional_angle_of_identical_branches_is_zero() -> None:
    u = dd_unit(5e3, 5e3, 1e6, 1e-7, 0)
    assert conditional_angle(u, u) == pytest.approx(0.0, abs=1e-7)


def test_init_populations_are_normalised() -> None:
    p0, pm, pp = init_populations(50e6)
    assert p0 + pm + pp == pytest.approx(1.0)
    assert 0.5 < p0 < 0.95 and pm == pytest.approx(pp)


def test_readout_phase_is_gaussian_at_register_couplings() -> None:
    ro = Readout("r", 0.0, 1000, 2.5e-6)
    sd = readout_phase_sd(ro, 50e6)
    cyc = OpticalCycle(excitation=50e6)
    for a in (2.66e3, 10e3):
        exact = 0.5 * sum(abs(readout_coherence(cyc, a, 1000, 1e-6, f)) for f in (True, False))
        assert exact == pytest.approx(math.exp(-((2 * math.pi * a * sd) ** 2) / 2), rel=2e-4)


def test_codes_are_valid_stabilizer_codes() -> None:
    for code in (FIVE_QUBIT, PHASE_FLIP, rotated_surface_code(3), rotated_surface_code(5)):
        assert all(_commutes(a, b) for a in code.stabilizers for b in code.stabilizers)
        assert all(_commutes(s, lg) for s in code.stabilizers for lg in code.logicals.values())
        assert not _commutes(code.logicals["x"], code.logicals["z"])
    assert len(rotated_surface_code(3).stabilizers) == 8


def test_noiseless_memories_have_no_logical_error() -> None:
    quiet = NVRTParams(
        ideal_register(5, 10e3),
        QUIET_READOUT,
        p_plus=0.0,
        p_minus=0.0,
        t1=1e12,
        t2_dd=1e12,
        excitation=1e3,
    )
    for basis in ("x", "z"):
        rec = sample_records(FIVE_QUBIT, quiet, 2, basis, 2000, 3)
        assert rec[:, -1].sum() <= 1  # the 1-repetition readout still dephases at the 1e-7 level
    reg9 = NVRTParams(
        ideal_register(9, 10e3),
        QUIET_READOUT,
        p_plus=0.0,
        p_minus=0.0,
        t1=1e12,
        t2_dd=1e12,
        excitation=1e3,
    )
    for basis in ("x", "z"):
        assert run_css(rotated_surface_code(3), reg9, 2, basis, 2000, 5)["errors"] == 0


def test_dark_period_events_follow_the_rates() -> None:
    prm = NVRTParams(ideal_register(5, 10e3), QUIET_READOUT, p_plus=0.1, p_minus=0.05)
    smp = NoiseSampler(prm, np.random.default_rng(1))
    flip, z = smp.dark([0, 1, 2, 3], 200_000)
    t_dark = 4 * prm.register.gate_time[0] + 2 * prm.t_map
    p_event = 0.1 + (1 - 0.1) * (1 - math.exp(-0.5 * (prm.omega + prm.gamma) * t_dark))
    hit = np.any(z, axis=1).mean()
    assert hit < p_event + 0.01  # every data burst needs a +1 event
    assert hit > 0.5 * p_event  # and most +1 events dephase (3 pi A t >> 1)
    assert flip.mean() > 0.05 + 0.5 * 0.1 - 0.01


def test_fit_rounds_recovers_parameters_and_flags_saturation() -> None:
    e0, er = 0.03, 0.02
    eps = [0.5 * (1 - (1 - 2 * e0) * (1 - 2 * er) ** r) for r in (1, 2, 3)]
    f0, fr, sat = fit_rounds(eps, [1, 2, 3])
    assert (f0, fr, sat) == (pytest.approx(e0, abs=1e-9), pytest.approx(er, abs=1e-9), False)
    assert fit_rounds([0.47, 0.49, 0.5], [1, 2, 3])[2] is True


def test_baselines_match_their_measurements() -> None:
    assert baseline_dark(8.2e-3) == pytest.approx(0.5 * (1 - math.exp(-1)))
    # B2 reproduces F = 0.87 at 1 s by construction: p = 1.5 (1 - F)
    assert baseline_illuminated(1.0, 0.87) == pytest.approx(1.5 * 0.13)
    assert baseline_illuminated(1e-2, 0.82) > baseline_illuminated(1e-2, 0.87)


def test_coherent_and_twirled_state_vectors_agree_with_stim() -> None:
    from alphaqchip.qec.nv_rt_register import lookup_decode
    from alphaqchip.qec.statevector import coherent_records

    prm = NVRTParams(ideal_register(3, 10e3), Readout("b", 0.0, 300, 6e-6), p_plus=0.0, p_minus=0.0)
    train = sample_records(PHASE_FLIP, prm, 2, "z", 200_000, 11)
    stim_p = lookup_decode(train, sample_records(PHASE_FLIP, prm, 2, "z", 20_000, 12))
    sv_p = lookup_decode(train, coherent_records(PHASE_FLIP, prm, 2, "z", 20_000, 13, twirl=True))
    a, b = stim_p["errors"] / 20_000, sv_p["errors"] / 20_000
    assert abs(a - b) < 4 * math.sqrt(max(a, 1e-3) / 20_000) + 2e-3


def test_gate_scores_a_failing_design_as_fail() -> None:
    from alphaqchip.verification import SetResult, load_gate, score

    gate = load_gate(1)
    assert gate["criteria"]["C2_repeated_stabilizers"]["threshold"] == 0.05
    bad = SetResult(
        eps_prep=0.3,
        eps_round=0.2,
        eps_round_upper=0.21,
        saturated=False,
        round_time_s=0.01,
        baseline_best=0.004,
        baseline_best_weakest=0.005,
        eps_round_d3=0.1,
        eps_round_d5=0.3,
    )
    v = score(bad, bad)
    st = {c["criterion"]: c["status"] for c in v["criteria"]}
    assert st == {"C1": "fail", "C2": "fail", "C3": "pass", "C4": "fail", "C5": "fail"}
    assert v["build_candidate"] is False
