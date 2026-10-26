"""Phase II regression tests: the no-go audit models, the SiC benchmark, leakage-aware QEC, the
trajectory cross-check, the metrics and the reproduction harness.

These tests establish implementation consistency (analytical limits, fixed regressions,
provenance links), not experimental physical validity.
"""

from __future__ import annotations

import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml

from alphaqchip.arch.qec_sim import NoiseParams, surface_memory
from alphaqchip.phase2.en_memory import (
    ENSystem,
    Storage,
    _initial_state,
    _nuclear_reduced,
    exit_rate,
    g1_for_t1,
    hamiltonian_rot,
    jump_operators,
    liouvillian,
    one_over_e,
    storage_curve,
    unvec,
    vec,
)
from alphaqchip.phase2.leakage import LeakageParams, leaky_memory
from alphaqchip.phase2.metrics import (
    distance_for,
    per_round,
    ratio_ci,
    report,
    scaling_fit,
    wilson,
)
from alphaqchip.phase2.readout import direct_bound
from alphaqchip.phase2.readout_corr import majority_readout
from alphaqchip.phase2.sic import PL6Register, coherence_lifetime
from alphaqchip.phase2.spectators import crosstalk
from alphaqchip.phase2.trajectories import TrajParams, pulse_unitary, run_memory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

N15 = ENSystem(s=1.5, i=0.5, d_hz=17.17e6, a_par_hz=-22.25e6, a_perp_hz=-22.25e6,
               gamma_n_hz_t=-4.316e6, b0_t=0.34)


def _noise() -> NoiseParams:
    return NoiseParams(p2_depol=1e-3, p2_dephase=1e-3, p1=1e-4, data_z=1e-3, data_x=1e-4,
                       data_depol=1e-4, p_meas=1e-3, p_init=1e-3, p_zz=1e-4)


# ------------------------------------------------------------ no-go audit item 1: e-n memory
def test_slow_jump_limit_is_inverse_exit_rate() -> None:
    sy = ENSystem(0.5, 0.5, 0.0, 10e6, 0.0, -4.316e6, 0.34)
    times = np.logspace(-7, -2, 300)
    c = storage_curve(sy, Storage(0.5, (0.5, -0.5)), 100e-6, times)
    assert one_over_e(times, c["coherence"]) == pytest.approx(200e-6, rel=1e-3)


def test_fast_jumps_give_motional_narrowing() -> None:
    a_hz, t1 = 1e6, 1e-9
    sy = ENSystem(0.5, 0.5, 0.0, a_hz, 0.0, -4.316e6, 0.34)
    times = np.logspace(-7, 0, 300)
    c = storage_curve(sy, Storage(0.5, (0.5, -0.5)), t1, times)
    a = 2 * math.pi * a_hz / 2
    assert one_over_e(times, c["coherence"]) == pytest.approx(1 / (a * a * t1), rel=1e-3)


def test_s32_exit_times_are_fractions_of_the_central_t1() -> None:
    g1 = g1_for_t1(1.5, 1.0)
    assert 1 / exit_rate(1.5, 0.5, g1) == pytest.approx(2 / 7, rel=1e-6)
    assert 1 / exit_rate(1.5, 1.5, g1) == pytest.approx(2 / 3, rel=1e-6)


def test_driven_storage_matches_the_residual_shift_estimate() -> None:
    """Regression for the 7-point quadrature artifact: with 41 points the 5 K, 1 GHz,
    12.6 kHz case follows the Gaussian estimate sqrt(2) / (2 pi A m' sigma / Omega)."""
    import phase2_audit_memory as audit

    assert len(audit.GH[0]) == 41
    omega, sigma, t1, pair = 1e9, 12.6e3, 0.34, (0.5, -0.5)
    st = Storage(m_s=0.5, pair=pair, protocol="driven", omega_hz=omega)
    ls = jump_operators(N15, g1_for_t1(1.5, t1))
    rho0 = _initial_state(N15, st)
    de, dn = N15.dims
    xs, ws = np.polynomial.hermite_e.hermegauss(41)
    ws = ws / ws.sum()
    times = np.linspace(50e-6, 1.5e-3, 60)
    acc = np.zeros(len(times), dtype=complex)
    from scipy.linalg import expm

    for x, w in zip(xs, ws, strict=True):
        lv = liouvillian(hamiltonian_rot(N15, omega, detuning_hz=sigma * x), ls)
        for k, t in enumerate(times):
            acc[k] += w * _nuclear_reduced(unvec(expm(lv * t) @ vec(rho0), de * dn), N15)[0, 1]
    t_1e = one_over_e(times, list(2 * np.abs(acc)))
    shift = 22.25e6 * 1.5 * sigma / omega
    assert t_1e == pytest.approx(math.sqrt(2) / (2 * math.pi * shift), rel=0.1)


# ----------------------------------------------------------------- item 2: readout bounds
def test_direct_readout_bound() -> None:
    assert direct_bound(49.7e-6, 0.005) == pytest.approx(0.25e-6, rel=0.01)


# ------------------------------------------------------------ item 5: leakage-aware sampling
def test_round_marker_only_when_requested() -> None:
    def count(marker: bool) -> int:
        c = surface_memory(3, 4, _noise(), marker=marker).flattened()
        return sum(1 for i in c if i.name == "DEPOLARIZE1" and i.gate_args_copy()[0] == 0.0)

    assert count(False) == 0
    assert count(True) == 4


def test_no_leakage_means_no_leaked_qubits() -> None:
    r = leaky_memory(_noise(), LeakageParams(0.0, 1e-3, 0.5), 3, 3, 256, seed=2)
    assert r["stationary_leaked_fraction"] == 0.0
    assert r["mean_leaked_fraction"] == 0.0


def test_reset_clears_returns_measured_ancillas() -> None:
    """Regression: measure-reset (MR) instructions must clear leakage when reset_clears."""
    lk = LeakageParams(0.05, 0.0, 0.0, stationary_start=False)
    a = leaky_memory(_noise(), lk, 3, 3, 256, seed=3)
    b = leaky_memory(_noise(), replace(lk, reset_clears=True), 3, 3, 256, seed=3)
    assert b["mean_leaked_fraction"] < a["mean_leaked_fraction"]


# ---------------------------------------------------------------- item 6: correlated readout
def test_majority_readout_reproduces_the_audit_value() -> None:
    r = majority_readout(5, 0.074, 0.0, 0.05, 0.0021215, False, shots=200_000, seed=4)
    assert r["error"] == pytest.approx(0.0049, abs=6e-4)


# ------------------------------------------------------------------- item 7: spectators
def test_shelving_protects_and_unshelved_storage_is_destroyed() -> None:
    shelved = crosstalk(25.0, 1.5, 2e-6, True)
    unshelved = crosstalk(25.0, 0.5, 2e-6, True)
    assert shelved["stored_coherence"] > 0.999
    assert unshelved["stored_coherence"] < 0.05


# ------------------------------------------------------- trajectory cross-check regressions
def test_pulse_angle_on_the_central_transition() -> None:
    psi = np.zeros(4, dtype=complex)
    psi[1] = 1.0
    half = np.abs(pulse_unitary(math.pi / 2, "y", 1.11e6, 0.0) @ psi) ** 2
    full = np.abs(pulse_unitary(math.pi, "y", 1.11e6, 0.0) @ psi) ** 2
    assert half[1] == pytest.approx(0.5, abs=0.01) and half[2] == pytest.approx(0.5, abs=0.01)
    assert full[2] > 0.99
    assert half[0] + half[3] < 1e-3


def test_noise_free_trajectories_make_no_logical_errors() -> None:
    r = run_memory(TrajParams(sigma_hz=0.0, idle_s=0.0), 1, 30, seed=1)
    assert r["logical_error"] == 0.0


# --------------------------------------------------------------------- SiC benchmark
def test_pl6_nuclear_lifetimes_follow_the_slow_jump_limit() -> None:
    times = np.logspace(-6, math.log10(3e-3), 160)
    reg = PL6Register(t1=149e-6, r_dq=0.5)
    in_minus1 = coherence_lifetime(reg, (-1, 0, 1), (-1, 1, 0), times, False)["t_1e_s"]
    in_zero = coherence_lifetime(reg, (0, 0, 1), (0, 1, 0), times, False)["t_1e_s"]
    assert in_minus1 == pytest.approx(3 * 149e-6 / 1.5, rel=0.01)
    assert in_zero == pytest.approx(1.5 * 149e-6, rel=0.01)


def test_pl6_electron_coherence_is_t2_star_in_the_model() -> None:
    """Records the known benchmark mismatch: the model gives T2* (1.75 us) for the e-n Bell
    state, while Ren 2026 measured 1.06 +- 0.05 us (sic_benchmarks.md, section 4)."""
    times = np.linspace(0.0, 4e-6, 81)
    t = coherence_lifetime(PL6Register(), (0, 0, 0), (-1, 1, 0), times, True)["t_1e_s"]
    assert t == pytest.approx(1.75e-6, rel=0.02)
    assert abs(t * 1e6 - 1.06) > 2 * 0.05


def test_sic_benchmark_config_points_to_existing_records() -> None:
    cfg = yaml.safe_load((ROOT / "configs/phase2/sic_pl6_register.yaml").read_text())
    ev = yaml.safe_load((ROOT / "configs/evidence/sic.yaml").read_text())
    records = ev["records"] if isinstance(ev, dict) else ev
    ids = {r["id"] for r in records}
    for tg in cfg["targets"]:
        assert tg["record"] in ids
    for n in cfg["register"]["nuclei"]:
        assert n["record"] in ids


# ------------------------------------------------------------------------------- metrics
def test_per_round_inverts_the_repeated_channel() -> None:
    eps, rounds = 2e-3, 7
    p_shot = 0.5 * (1 - (1 - 2 * eps) ** rounds)
    assert per_round(p_shot, rounds) == pytest.approx(eps, rel=1e-12)
    lo, hi = wilson(50, 1000)
    assert lo < 0.05 < hi


def test_ratio_ci_and_scaling_fit() -> None:
    lam = ratio_ci(400, 100_000, 5, 200, 100_000, 7)
    assert lam["lo"] < lam["Lambda"] < lam["hi"]
    fit = scaling_fit({5: 4e-3, 7: 2e-3})
    assert fit["Lambda_fit"] == pytest.approx(2.0, rel=1e-12)
    assert distance_for(6e-4, fit) == 11.0
    assert math.isinf(distance_for(1e-6, {"C": 1.0, "Lambda_fit": 0.9}))


def test_report_fits_only_d5_and_above_and_flags_break_even() -> None:
    eps = {3: 2e-2, 5: 3e-3, 7: 1.5e-3, 9: 7.5e-4}
    r = report(eps, 3e-4, 1e-3)
    assert r["8_predicted_scaling"]["fitted_distances"] == [5, 7, 9]
    assert r["8_predicted_scaling"]["Lambda_fit"] == pytest.approx(2.0, rel=1e-9)
    assert r["7_break_even"]["achieved"] is True
    assert r["4_suppression_ratio"]["5->7"]["Lambda"] == pytest.approx(2.0)


# ---------------------------------------------------- candidate C island and the search
def test_island_round_time_and_matched_memory() -> None:
    from phase2_candidate_c import Island
    from phase2_qec_metrics import matched_physical

    isl = Island()
    assert isl.k_sub() == pytest.approx(14.64, rel=1e-3)
    assert isl.round_time() == pytest.approx(323.1e-6, rel=1e-3)
    assert matched_physical(isl) == pytest.approx(2.33e-3, rel=0.01)


def test_archsearch_filters_and_unmeasured_lists() -> None:
    from phase2_archsearch import Design, filters, unmeasured

    strong = Design("NV", 300.0, 2e6, "100x", "improved", True, "phase_flip_3")
    cold_pl6 = Design("PL6", 250.0, 20e3, "100x", "improved", True, "phase_flip_3")
    dim = Design("NV", 300.0, 20e3, "1x", "computed", False, "phase_flip_3")
    best = Design("NV", 300.0, 20e3, "100x", "improved", True, "phase_flip_3")
    assert any(w.startswith("F1") for w in filters(strong))
    assert any(w.startswith("F2") for w in filters(cold_pl6))
    assert any(w.startswith("F3") for w in filters(dim))
    assert filters(best) == []
    assert len(unmeasured(best)) == 3


# ------------------------------------------------------------------ reproduction harness
def test_reproduction_compare_tolerances_and_skips() -> None:
    from phase2_reproduce import compare

    n, _, bad = compare({"a": 1.0, "wall_s": 3.0, "b": [1, 2]},
                          {"a": 1.0 + 1e-13, "wall_s": 9.0, "b": [1, 2]})
    assert bad == [] and n == 3
    _, _, bad = compare({"a": 1.0}, {"a": 1.1})
    assert bad
    _, _, bad = compare({"a": 1.0, "new": 2}, {"a": 1.0})
    assert bad and "only in new" in bad[0]
