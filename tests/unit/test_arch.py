"""Architecture-breakthrough program (alphaqchip.arch): physics checks and one regression test
per bug fixed while building it."""

from __future__ import annotations

import math

import numpy as np
import pytest

from alphaqchip.arch import decoupling as dc
from alphaqchip.arch import grape as gr
from alphaqchip.arch import highfid as hf
from alphaqchip.arch.addressing import (
    P_THRESHOLD,
    central_pulse_error,
    classes_hex_estimate,
    same_class_tolerance,
)
from alphaqchip.arch.designs import (
    majority_error,
    readout_routes,
    round_budget,
    species_at,
)
from alphaqchip.arch.dipolar import J0_HZ_NM3, zz_coupling
from alphaqchip.arch.hybrid import cycles_for_error, molecule_t1
from alphaqchip.arch.noise import order_analysis, ou_phase_variance, ou_phase_variance_spectral


# ----------------------------------------------------------------------------- noise model
def test_ou_time_domain_matches_spectral_integral() -> None:
    """Regression: the exact time-domain OU phase variance replaced slow quadrature (408 s);
    the two must agree."""
    b, tau = 5e5, 7.6e-6
    for n, t in ((1, 10e-6), (4, 20e-6), (16, 40e-6)):
        a = ou_phase_variance(b, tau, n, t)
        s = ou_phase_variance_spectral(b, tau, n, t)
        assert a == pytest.approx(s, rel=1e-5)


def test_order_analysis_finds_sz_linear_dephasing() -> None:
    res = order_analysis(samples=2000)
    assert 0.8 < res["p_Sz_linear"] < 1.4
    assert res["share_of_dq_decay_Sz2_upper95"] < 0.3


# ----------------------------------------------------------------------------- pulses, classes
def test_central_pulse_is_a_pi_rotation_when_satellites_are_far() -> None:
    """Regression: the drive was S_x instead of (Omega/2) S_x, which gave a 2 pi rotation and
    an error of 0.67 everywhere."""
    r = central_pulse_error(5e9, 10e6, "square")
    assert r["gate_error"] < 1e-3
    assert r["duration_s"] == pytest.approx(1 / (2 * 10e6))


def test_central_pulse_leaks_when_rabi_approaches_dprime() -> None:
    slow = central_pulse_error(17.17e6, 10e6)
    fast = central_pulse_error(17.17e6, 50e6)
    assert slow["leakage"] < 1e-3 < fast["leakage"]


def test_same_class_tolerance_halves_for_spin_three_halves() -> None:
    j_half = same_class_tolerance(2e-6, 0.5)
    j_32 = same_class_tolerance(2e-6, 1.5)
    assert j_32 == pytest.approx(j_half / 2)
    # global decoupling cannot remove the isotropic S = 3/2 exchange
    assert same_class_tolerance(2e-6, 1.5, residual=1e-3) == pytest.approx(j_32)


def test_hexagonal_class_count_grows_with_interaction_radius() -> None:
    a = classes_hex_estimate(3.0, 1e3)
    b = classes_hex_estimate(3.0, 1e2)
    assert b["K_hex"] > a["K_hex"] > 1
    assert a["R_nm"] == pytest.approx((J0_HZ_NM3 / 1e3) ** (1 / 3))


def test_dipolar_coupling_along_and_across_the_field() -> None:
    z = np.array([0.0, 0.0, 1.0])
    along = zz_coupling(np.array([0.0, 0.0, 3.0]), z)
    across = zz_coupling(np.array([3.0, 0.0, 0.0]), z)
    assert along == pytest.approx(-2 * across)
    assert abs(across) == pytest.approx(J0_HZ_NM3 / 27.0)


# ----------------------------------------------------------------------------- decoupling
def test_wahuha_cancels_a_spin_half_pair_but_not_spin_three_halves() -> None:
    sh = dc.residual_fraction(1e6, "spin_half", [0.05])[0]["residual_fraction"]
    s32 = dc.residual_fraction(1e6, "s32_central", [0.05])[0]["residual_fraction"]
    assert sh < 1e-2
    assert s32 > 0.3


def test_heteronuclear_zz_scaled_by_one_third() -> None:
    assert dc.heteronuclear_scaling(0.2e6, 50e6, 6 / 50e6 * 10) == pytest.approx(1 / 3, abs=0.03)


# ----------------------------------------------------------------------------- optimal control
def _clusters() -> tuple[gr.Cluster, gr.Cluster]:
    cpl = {(0, 1): 1e6, (1, 2): 1e6, (0, 2): 0.125e6}
    return gr.Cluster((0.0, 20e6, 0.0), cpl), gr.Cluster((0.0, 20e6, 45e6), cpl)


def test_lie_closure_detects_symmetry() -> None:
    """Regression: unnormalised commutators produced round-off directions and a spurious
    full algebra (63) for the symmetric cluster."""
    sym, dist = _clusters()
    assert gr.lie_dimension(sym) < 63
    assert gr.lie_dimension(dist) == 63


def test_grape_gradient_is_exact() -> None:
    """Regression: the gradient check was a stub; the Frechet gradient must match finite
    differences."""
    _, dist = _clusters()
    assert gr.gradient_check(dist, gr.cz(3, 0, 1), 0.5e-6, 8, 10e6) < 1e-6


# ----------------------------------------------------------------------------- Stage 2
def test_cz_gate_is_exact_in_the_ideal_limit() -> None:
    r = hf.cz_gate(1.93e6, 200e6, dprime_hz=500e6, mode="free")
    assert r["infidelity"] < 1e-4


def test_noisy_cz_uses_a_fixed_frame() -> None:
    """Regression: the noisy fidelity re-optimised the local-Z frame for every noise shot,
    absorbing random detunings (5 nm: 4.7e-4 instead of about 4e-3)."""
    j = J0_HZ_NM3 / 5.0**3
    clean = hf.cz_gate(j, 11.12e6, mode="free")
    noisy = hf.cz_gate(j, 11.12e6, mode="free", sigma_hz=12.6e3, shots=100, seed=3)
    theta = 2 * math.pi * 12.6e3 * clean["duration_ns"] * 1e-9
    assert noisy["infidelity"] - clean["infidelity"] > 0.5 * 2 * theta**2 / 6 * 4 / 5


def test_spectral_gaps_isotopes() -> None:
    g14 = {g["m_I"]: g["gap_MHz"] for g in hf.selective_gaps("14N", hf.d_prime(0.0))}
    g15 = {g["m_I"]: g["gap_MHz"] for g in hf.selective_gaps("15N", hf.d_prime(0.0))}
    assert g14[1.0] == pytest.approx(2 * 17.17 - 2 * 15.86, abs=0.05)
    assert g14[0.0] == pytest.approx(15.86, abs=0.01)
    assert g15[0.5] == pytest.approx(2 * 17.17 - 22.25, abs=0.05)


def test_endor_enhancement_matches_the_hyperfine_estimate() -> None:
    r = hf.nuclear_rabi("14N", 0.34, 0.5)
    est = 1 + (15.86e6 / 2) / (hf.GAMMA_14N_HZ_T * 0.34) - 1  # A/(2 gamma_n B0), m_s-dependent
    enh = r["enhancement"]
    assert enh > 0.6 * est
    assert enh < 1.4 * est + 1


def test_storage_backaction_is_small() -> None:
    s = hf.storage_shift("14N", 0.15, 6.5e6)
    assert s["phase_per_dwell_rad"] < 0.02


# ----------------------------------------------------------------------------- designs
def test_molecule_t1_is_continuous_below_20k() -> None:
    """Regression: the 5 K value was used up to 20 K (overstating T1 at 10-20 K by up to 6x);
    1/T1 ~ T^1.3 from 5 to 20 K."""
    assert molecule_t1(5.0) == pytest.approx(0.34)
    assert molecule_t1(10.0) == pytest.approx(0.34 * 0.5**1.3)
    assert molecule_t1(19.99) / molecule_t1(20.01) == pytest.approx(1.0, abs=0.2)


def test_readout_routes_carry_the_measured_contradiction() -> None:
    rt = {r.name: r for r in readout_routes(300.0)}
    assert rt["non-resonant NV DEER"].status == "rejected"
    assert rt["nuclear QND via NV"].status == "rejected"
    low = {r.name.split(",")[0]: r for r in readout_routes(5.0)}
    assert "resonant NV" in low and low["resonant NV"].eps_meas <= 0.005


def test_species_coherence_capped_by_t1() -> None:
    for t in (300.0, 77.0, 5.0):
        for n in ("C9H8O_measured", "C9H8O_deuterated_purified"):
            sp = species_at(n, t)
            assert sp is not None and sp.t2_dd <= 2 * sp.t1 + 1e-12
    sp = species_at("C9H8O_measured", 295.0)
    assert sp is not None and sp.t2_hahn * 1e6 == pytest.approx(7.63, rel=0.03)


def test_nuclear_storage_bounded_by_electron_t1() -> None:
    rb = round_budget(2e-3, 3.3e-3, 5e-6, 1e-3, 1e-4, 1.1e-3, 0.005, 0.005, 1e-3)
    assert rb.t2n_needed is not None and rb.t2n_needed > 3.3e-3  # infeasible at 77 K


def test_majority_vote_and_photon_cycles() -> None:
    assert majority_error(0.1, 1) == pytest.approx(0.1)
    assert majority_error(0.1, 5) < 0.01
    from alphaqchip.arch.hybrid import NVReadout

    assert cycles_for_error(0.01, NVReadout(0.3, 0.3)) > cycles_for_error(0.1, NVReadout(0.3, 0.3))


# ----------------------------------------------------------------------------- search and QEC
def test_search_rejects_the_magic_angle_loophole() -> None:
    """Regression: a single-pair back-action rule let the optimiser hide data molecules at the
    magic angle of one NV; the worst-case angle must be used."""
    from alphaqchip.arch.search import Genome, hard_rejections

    g = Genome(family="B islands 2D", t_k=5.0, species="C9H8O_deuterated", r_nm=4.09,
               classes="15N +-1/2", delta_hz=22.25e6, route="resonant NV", nv_t2=20e-6,
               storage=False, b0=0.15, b1=6e-3, tracking=1.0)
    assert any("back-action" in h for h in hard_rejections(g))


@pytest.mark.optional
def test_qec_noise_insertion_reproduces_the_calibration() -> None:
    pytest.importorskip("stim")
    pytest.importorskip("pymatching")
    from alphaqchip.arch.qec_sim import NoiseParams, memory_point

    p = 0.004
    n = NoiseParams(p2_depol=p, p2_dephase=0.0, p1=p, data_z=0.0, data_x=0.0, data_depol=p,
                    p_meas=p, p_init=p)
    r = memory_point("surface", 3, n, max_shots=60_000, target_errors=300)
    assert r["per_round"] == pytest.approx(4.26e-3, rel=0.2)  # surface_code_calibration.json
    assert pytest.approx(0.011) == P_THRESHOLD


def test_search_counts_every_unmeasured_item() -> None:
    """Regression: the evidence gap omitted single-molecule NV readout for the non-resonant
    and QND routes at <= 10 K, and the 15N synthesis for 15N classes."""
    from alphaqchip.arch.search import Genome, hypotheses

    g = Genome(family="B islands 2D", t_k=5.0, species="C9H8O_deuterated", r_nm=4.5,
               classes="15N +-1/2", delta_hz=22.25e6, route="non-resonant NV DEER",
               nv_t2=20e-6, storage=True, b0=0.15, b1=6e-3, tracking=1.0)
    h = hypotheses(g)
    assert any("single-shot NV-DEER readout" in x for x in h)
    assert any("15N-labelled" in x for x in h)
