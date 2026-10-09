"""Closed-form physics used by the toy pipeline, checked against independent values."""

import math
from typing import Any

import numpy as np
import pytest

from alphaqchip.control.gates import (
    coherence_limited_infidelity,
    cz_duration_from_ising,
    depolarizing_parameter,
)
from alphaqchip.core.constants import FREE_ELECTRON_G, PROTON_GAMMA_HZ_PER_T
from alphaqchip.cost.device_cost import carnot_input_power
from alphaqchip.cost.manufacturing import gaussian_placement_yield
from alphaqchip.device.initialization import thermal_init_error, thermal_polarization
from alphaqchip.device.readout import (
    poisson_threshold_error,
    poisson_threshold_readout,
    repetitive_readout_error,
)
from alphaqchip.materials.isotopes import (
    ISOTOPES,
    SPIN_BEARING_ONLY,
    elements,
    isotope,
    natural_abundances,
)
from alphaqchip.spin.coherence import enforce_t2_bound, t2_bath_scaled
from alphaqchip.spin.noise import (
    idle_process_infidelity,
    pauli_twirled_idle,
    t2_star_from_quasistatic,
)
from alphaqchip.spin.tensors import dipolar_prefactor_ee, dipolar_secular_ee
from alphaqchip.workflows.evaluate_candidate import build_pipeline


def test_dipolar_coupling_two_electrons_one_nanometre() -> None:
    # (mu0/4pi) g^2 muB^2 / (h r^3) at r = 1 nm, g = 2.0023: about 52 MHz
    assert dipolar_prefactor_ee() / 1e-27 == pytest.approx(52.04e6, rel=2e-3)
    assert float(dipolar_secular_ee(2e-9)) == pytest.approx(52.04e6 / 8, rel=2e-3)
    magic = math.acos(1 / math.sqrt(3))
    assert abs(float(dipolar_secular_ee(1e-9, magic))) < 1e-6


def test_thermal_polarisation_at_room_temperature() -> None:
    f = FREE_ELECTRON_G * 1.399624e10 * 0.35  # Hz at 0.35 T (muB/h = 13.996 GHz/T)
    p = float(thermal_polarization(f, 300.0))
    assert p == pytest.approx(7.85e-4, rel=1e-2)
    assert float(thermal_init_error(f, 300.0)) == pytest.approx(0.5 * (1 - p))
    assert float(thermal_polarization(f, 0.015)) == pytest.approx(1.0, abs=1e-6)


def test_pauli_twirled_idle_channel() -> None:
    px, py, pz = pauli_twirled_idle(1e-6, 1e-3, 2e-3)  # T2 = 2 T1: no pure dephasing
    assert float(px) == pytest.approx(float(py))
    assert float(pz) == pytest.approx(
        0.5 * -math.expm1(-1e-6 / 2e-3) - 0.25 * -math.expm1(-1e-6 / 1e-3)
    )
    small = float(idle_process_infidelity(1e-9, 1.0, 1e-3))
    assert small == pytest.approx(1e-9 / 4 + 1e-9 / 2e-3, rel=1e-3)


def test_coherence_limited_gate_error_first_order() -> None:
    t, T1, T2 = 1e-8, 1e-3, 5e-4
    one = float(coherence_limited_infidelity(t, [T1], [T2]))
    assert one == pytest.approx(t / (6 * T1) + t / (3 * T2), rel=1e-3)
    two = float(coherence_limited_infidelity(t, [T1, T1], [T2, T2]))
    # process infidelities add, d = 4 -> average = 4/5 * process
    assert two == pytest.approx(0.8 * 2 * (t / (4 * T1) + t / (2 * T2)), rel=1e-3)


def test_gate_time_and_depolarising_conversions() -> None:
    assert float(cz_duration_from_ising(1e6)) == pytest.approx(5e-7)
    assert float(depolarizing_parameter(1e-3, 1)) == pytest.approx(1.5e-3)
    assert float(depolarizing_parameter(1e-3, 2)) == pytest.approx(1.25e-3)


def test_t2_bound_and_bath_scaling() -> None:
    capped, mask = enforce_t2_bound(np.array([1.0, 3.0]), np.array([1.0, 1.0]))
    np.testing.assert_allclose(capped, [1.0, 2.0])
    assert mask.tolist() == [False, True]
    # halving the bath concentration with a fully bath-limited T2 doubles T2 (exponent 1)
    assert float(t2_bath_scaled(1.0, 0.005, 0.01, 1.0)) == pytest.approx(2.0)
    assert float(t2_bath_scaled(1.0, 0.005, 0.01, 0.0)) == pytest.approx(1.0)
    assert float(t2_star_from_quasistatic(1.0 / (2 * math.pi) * math.sqrt(2))) == pytest.approx(1.0)


def test_poisson_readout() -> None:
    stats = poisson_threshold_readout(20.0, 1.0)
    assert stats.error < 1e-3
    assert poisson_threshold_readout(1.0, 1.0).error == pytest.approx(0.5)
    single = float(poisson_threshold_error(0.03, 0.021))
    many = float(repetitive_readout_error(0.03, 0.021, 5000))
    assert single > 0.45 and many < 0.05
    vec = poisson_threshold_error(np.array([20.0, 0.03]), np.array([1.0, 0.021]))
    assert vec.shape == (2,)
    assert float(vec[0]) == pytest.approx(stats.error, rel=1e-6)


def test_carnot_and_placement_yield() -> None:
    assert float(carnot_input_power(1.0, 4.0, 300.0)) == pytest.approx(74.0)
    assert float(carnot_input_power(1.0, 300.0, 300.0)) == 0.0
    assert float(gaussian_placement_yield(10e-9, 1e-9, 0.1)) == pytest.approx(
        math.erf(1 / math.sqrt(2))
    )


def test_isotope_table() -> None:
    for element in elements():
        total = sum(natural_abundances(element).values())
        if element in SPIN_BEARING_ONLY:
            assert 0.0 < total < 1.0
        else:
            assert total == pytest.approx(1.0, abs=2e-5)
    assert isotope("H", 1).gamma_hz_per_t == pytest.approx(PROTON_GAMMA_HZ_PER_T, rel=1e-4)
    assert isotope("N", 15).spin == 0.5 and isotope("N", 15).gamma_hz_per_t < 0
    assert isotope("N", 14).spin == 1.0
    assert isotope("C", 12).spin == 0.0
    assert ("Si", 29) in ISOTOPES


# ------------------------------------------------- telegraph (Kubo-Anderson) dephasing
def test_telegraph_rate_limits() -> None:
    from alphaqchip.spin.coherence import telegraph_dephasing_rate

    w = 1.0
    assert telegraph_dephasing_rate(1e-3, w) == pytest.approx(0.5e-6, rel=1e-6)  # delta^2 / 2w
    assert telegraph_dephasing_rate(1.0, w) == pytest.approx(w)  # critical damping
    assert telegraph_dephasing_rate(50.0, w) == pytest.approx(w)  # every jump randomises phase
    assert telegraph_dephasing_rate(0.0, w) == 0.0
    assert telegraph_dephasing_rate(1.0, 0.0) == 0.0  # frozen electron: no telegraph noise


def test_telegraph_coherence_exact_forms() -> None:
    from alphaqchip.spin.coherence import telegraph_coherence, telegraph_dephasing_rate

    t = np.linspace(0.0, 6.0, 13)
    assert np.allclose(telegraph_coherence(t, 1.0, 1.0), (1 + t) * np.exp(-t))
    # long-time slope of ln C equals the asymptotic rate (overdamped branch)
    c = telegraph_coherence(np.array([30.0, 31.0]), 0.5, 1.0)
    assert -np.diff(np.log(c))[0] == pytest.approx(telegraph_dephasing_rate(0.5, 1.0), rel=1e-6)


@pytest.mark.parametrize("delta", [0.5, 3.0])
def test_telegraph_coherence_matches_a_direct_simulation(delta: float) -> None:
    """Simulate +-delta frequency jumps at rate 1 and average exp(i phase)."""
    from alphaqchip.spin.coherence import telegraph_coherence

    rng = np.random.default_rng(11)
    n, dt, steps = 20_000, 0.002, 2_000
    state = rng.choice([-1.0, 1.0], size=n)  # stationary start
    phase = np.zeros(n)
    times, simulated = [], []
    p_flip = 1.0 - np.exp(-dt)
    for k in range(1, steps + 1):
        phase += delta * state * dt
        state = np.where(rng.random(n) < p_flip, -state, state)
        if k % 400 == 0:
            times.append(k * dt)
            simulated.append(np.mean(np.cos(phase)))  # the sine average vanishes by symmetry
    exact = telegraph_coherence(np.array(times), delta, 1.0)
    assert np.allclose(simulated, exact, atol=0.015)


def test_nuclear_t2_includes_electron_flip_dephasing(app_config: Any) -> None:
    """15N@C60 (A = 22 MHz >> flip rate): every electron flip randomises the nuclear phase,
    so the limit is exactly 2 T1(electron), sample by sample."""
    from tests.conftest import candidate_for

    cand = candidate_for("fullerene/full_15n_c60")
    on = build_pipeline(app_config.physics, app_config.cost, app_config.scaling)
    ev = on.evaluate(cand, n_samples=64, seed=2)
    limit, t1e = ev.outputs["comp.n.T2_hyperfine_limit"], ev.outputs["comp.e.T1"]
    assert limit.value == pytest.approx(2.0 * t1e.value, rel=1e-9)
    assert ev.outputs["comp.n.T2_hahn"].value < limit.value
    physics = app_config.physics.model_copy(update={"hyperfine_telegraph_dephasing": False})
    off = build_pipeline(physics, app_config.cost, app_config.scaling).evaluate(
        cand, n_samples=64, seed=2
    )
    assert "comp.n.T2_hyperfine_limit" not in off.outputs
    assert off.outputs["comp.n.T2_hahn"].value > ev.outputs["comp.n.T2_hahn"].value
