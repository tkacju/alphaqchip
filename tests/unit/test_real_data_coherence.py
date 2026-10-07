"""Real-data coherence: Orbach T1 law, database structures, CCE plumbing, 15N@C60 seed."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from scipy import constants

from alphaqchip.architectures import build_candidate
from alphaqchip.config import load_architecture, load_config, parse_temperature
from alphaqchip.core.models import TemperatureScaling
from alphaqchip.core.units import convert_scalar
from alphaqchip.databases.optimade import OptimadeStructure
from alphaqchip.materials.isotopes import isotope
from alphaqchip.spin.cce import (
    CceResult,
    CceSpec,
    CceUnavailableError,
    CentralSpin,
    Structure,
    find_python,
    qubit_states,
    revival_times,
    run_cce,
)
from alphaqchip.spin.coherence import t1_orbach
from alphaqchip.workflows.evaluate_candidate import build_pipeline

STRUCTURES = Path(__file__).resolve().parents[2] / "data" / "examples" / "structures"
GAP_32_MEV = convert_scalar(32.0, "meV", "J")


@pytest.fixture(scope="module")
def pipeline():
    cfg, _ = load_config([])
    return build_pipeline(cfg.physics, cfg.cost, cfg.scaling)


# ------------------------------------------------------------------ Orbach law
def test_orbach_law_is_anchored_and_follows_the_bose_factor():
    assert t1_orbach(120e-6, 300.0, 300.0, GAP_32_MEV) == pytest.approx(120e-6)
    kt250, kt300 = constants.k * 250.0, constants.k * 300.0
    expected = np.expm1(GAP_32_MEV / kt250) / np.expm1(GAP_32_MEV / kt300)
    assert t1_orbach(1.0, 300.0, 250.0, GAP_32_MEV) == pytest.approx(expected)
    assert t1_orbach(1.0, 300.0, 350.0, GAP_32_MEV) < 1.0 < expected


def test_temperature_scaling_needs_its_parameters():
    with pytest.raises(ValueError, match="orbach_gap"):
        TemperatureScaling(process="orbach")
    with pytest.raises(ValueError, match="T1_exponent"):
        TemperatureScaling(process="power_law")


# ------------------------------------------------------------------ database structures
def test_c60_structure_from_materials_project():
    s = Structure.load(STRUCTURES / "c60_mp-667273.json")
    assert s.source["entry"] == "mp-667273" and "Materials Project" in s.source["database"]
    center = s.molecule_center()
    cell = s.cell_array
    frac = np.linalg.solve(cell.T, (s.positions_array - center).T).T
    frac -= np.round(frac)
    radii = np.linalg.norm(frac @ cell, axis=1)
    assert len(radii) == 60 and np.allclose(radii, 3.55, atol=0.05)  # C60 cage radius
    nearest = min(float(np.linalg.norm(v)) for v in cell)
    assert nearest == pytest.approx(10.08, abs=0.02)  # fcc C60; measured 10.02 A
    moved = s.shifted(center).molecule_center()
    frac0 = np.linalg.solve(cell.T, moved)
    assert np.allclose(frac0 - np.round(frac0), 0.0, atol=1e-6)


def test_diamond_structure_from_cod_has_element_symbols():
    s = Structure.load(STRUCTURES / "diamond_cod-9008564.json")
    assert s.symbols == ("C",) * 8 and s.source["entry"] == "9008564"


def test_optimade_species_labels_map_to_elements():
    st = OptimadeStructure(
        provider="cod",
        id="x",
        species_at_sites=["C", "C_2_555", "Si1"],
        species_symbols={"C": "C", "C_2_555": "C"},
    )
    assert st.site_symbols == ["C", "C", "Si"]
    assert st.composition == {"C": 2, "Si": 1}


# ------------------------------------------------------------------ CCE plumbing
def test_qubit_states_in_the_sz_basis():
    alpha, beta = qubit_states(1.5, 0.5, -0.5)
    assert alpha == (0.0, 1.0, 0.0, 0.0) and beta == (0.0, 0.0, 1.0, 0.0)
    with pytest.raises(ValueError, match="not a level"):
        qubit_states(1.0, 0.5, 0.0)


def test_t2_from_a_coherence_curve():
    t = np.linspace(0.0, 4.0, 401)
    curve = np.exp(-((t / 1.5) ** 2))
    result = CceResult("k", t, np.vstack([curve, curve]), (10, 10), {})
    assert result.t2_ms() == pytest.approx(1.5, rel=1e-2)
    t2, n = result.stretched_fit()
    assert t2 == pytest.approx(1.5, rel=1e-3) and n == pytest.approx(2.0, rel=1e-3)


def _small_spec(seeds: tuple[int, ...] = (1,)) -> CceSpec:
    alpha, beta = qubit_states(1.0, -1.0, 0.0)
    return CceSpec(
        structure=Structure.load(STRUCTURES / "diamond_cod-9008564.json"),
        center=CentralSpin(spin=1.0, g=2.0030, alpha=alpha, beta=beta, D_hz=2.872e9),
        isotopes={"C": {"13C": 0.0107}},
        field_gauss=(0.0, 0.0, 500.0),
        times_ms=revival_times(2.0, 40, 0.05, isotope("C", 13).gamma_hz_per_t),
        seeds=seeds,
        r_bath=25.0,
        r_dipole=8.0,
        supercell=120.0,
        remove=(("C", (0.0, 0.0, 0.0)),),
        zdir=(1.0, 1.0, 1.0),
    )


def test_cce_spec_key_and_cache(tmp_path):
    spec = _small_spec()
    assert spec.key() == _small_spec().key() != _small_spec(seeds=(2,)).key()
    n = len(spec.times_ms)
    curve = [1.0] * 20 + [0.2] * (n - 20)
    cached = {"coherence": [curve], "bath_sizes": [7], "versions": {"pycce": "x"}}
    (tmp_path / f"{spec.key()}.json").write_text(json.dumps(cached))
    result = run_cce(spec, cache_dir=tmp_path)  # no worker needed: served from the cache
    assert result.coherence.shape == (1, n) and result.bath_sizes == (7,)
    assert spec.times_ms[19] < result.t2_ms() < spec.times_ms[20]


@pytest.mark.slow
def test_cce_worker_gives_nv_t2_near_the_measured_value(tmp_path):
    try:
        find_python()
    except CceUnavailableError:
        pytest.skip("PyCCE environment not installed (make install-cce)")
    result = run_cce(_small_spec(seeds=(1, 2)), cache_dir=tmp_path)
    assert 0.3 < result.t2_ms() < 2.0  # measured 0.65 ms (Mizuochi 2009)


# ------------------------------------------------------------------ sourced 15N@C60 seed
def test_fullerene_literature_seed_uses_real_data(pipeline):
    cand = build_candidate(load_architecture("fullerene/n15_c60_literature"))
    ev = pipeline.evaluate(cand, n_samples=256, seed=1)
    for key in (
        "comp.e.T1",
        "comp.e.T2_hahn",
        "comp.e.larmor_frequency",
        "comp.n.T2_hyperfine_limit",
    ):
        assert not ev.outputs[key].contains_toy, key
    t1 = ev.outputs["comp.e.T1"].value
    assert t1 == pytest.approx(120e-6, rel=0.1)  # Toth et al. 2008, crystalline, 300 K
    # the 15N memory at 300 K is limited by electron flips: 2 T1e for pi A >> 1/(2 T1e)
    assert ev.outputs["comp.n.T2_hyperfine_limit"].value == pytest.approx(2 * t1, rel=0.05)
    assert ev.contains_toy  # the readout and some control errors are still toy

    cold = build_candidate(
        load_architecture("fullerene/n15_c60_literature"), temperature=parse_temperature(250)
    )
    ev_cold = pipeline.evaluate(cold, n_samples=256, seed=1)
    ratio = ev_cold.outputs["comp.e.T1"].value / t1
    assert ratio == pytest.approx(float(t1_orbach(1.0, 300.0, 250.0, GAP_32_MEV)), rel=0.05)
    assert not ev_cold.outputs["comp.e.T1"].contains_toy  # Orbach law, measured gap


def test_intrinsic_nuclear_t2_is_consistent_with_its_t1(pipeline):
    # declared 15N T2 (135 ms at 10 K) exceeds 2 T1 (19 ms at 300 K): it is an intrinsic
    # dephasing time, so the declared-value check must not reject the design
    cand = build_candidate(load_architecture("fullerene/n15_c60_literature"))
    nuclear = cand.component("n").coherence
    assert nuclear.T2_intrinsic
    assert nuclear.T2_hahn.magnitude("s") > 2 * nuclear.T1.magnitude("s")
    ev = pipeline.evaluate(cand, n_samples=256, seed=1)
    assert ev.outputs["consistency.max_T2_over_2T1"].value <= 1.0
    t1, t2 = ev.outputs["comp.n.T1"].value, ev.outputs["comp.n.T2_hahn"].value
    limit = ev.outputs["comp.n.T2_hyperfine_limit"].value
    # rates add: intrinsic + electron flips + nuclear T1 (medians, so loose)
    expected = 1.0 / (1.0 / 0.135 + 1.0 / limit + 0.5 / t1)
    assert t2 == pytest.approx(expected, rel=0.1)


def test_toy_rules_still_taint(pipeline):
    toy = build_candidate(
        load_architecture("fullerene/full_15n_c60"), temperature=parse_temperature(250)
    )
    ev = pipeline.evaluate(toy, n_samples=64, seed=1)
    assert ev.outputs["comp.e.T1"].contains_toy
    assert ev.outputs["comp.e.T2_hahn"].contains_toy
