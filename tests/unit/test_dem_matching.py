"""Regression tests for the d = 3 correlated-error decoder artefact (Experimental Gate 0, WS1).

The artefact: pymatching's DEM merge keeps the first parallel edge's observable label, so with
a correlated ZZ channel the most common single error was decoded with a rare mechanism's
label. ``alphaqchip.qec.dem_matching`` merges with the maximum-likelihood label. These tests
compare three independently implemented decoders: the exact maximum-likelihood syndrome
table (``qec.exact_ml``), the corrected matching graph and Phase IV's Pauli-frame simulator
with its own graph (``phase4.frames``).
"""

from __future__ import annotations

import math
from dataclasses import replace

import numpy as np
import pytest

pytest.importorskip("stim")
pytest.importorskip("pymatching")

import stim

from alphaqchip.arch.qec_sim import NoiseParams, surface_memory
from alphaqchip.qec import dem_matching as dm
from alphaqchip.qec import exact_ml as ex
from alphaqchip.qec.correlated import per_round

# the minimal reproduction: data dephasing plus a weak nearest-neighbour ZZ, nothing else
MINIMAL = NoiseParams(p2_depol=0.0, p2_dephase=0.0, p1=0.0, data_z=6.6e-3, data_x=0.0,
                      data_depol=0.0, p_meas=0.0, p_init=0.0, p_zz=1e-4)
# Phase II-IV island base noise (scripts/phase2_candidate_c.py, Island().channels())
ISLAND = NoiseParams(p2_depol=1.7225e-3, p2_dephase=7.637906e-4, p1=3.177033e-4,
                     data_z=6.583383e-3, data_x=6.940391e-4, data_depol=2e-4, p_meas=4.9e-3,
                     p_init=4.9e-3, p_zz=1e-4)
STANDARD = NoiseParams(p2_depol=4e-3, p2_dephase=1e-3, p1=1e-3, data_z=8e-3, data_x=1e-3,
                       data_depol=1e-3, p_meas=5e-3, p_init=5e-3)


def _boundary_label(m: object, node: int) -> set[int]:
    edges = [a for u, v, a in m.edges() if u == node and v is None]  # type: ignore[attr-defined]
    assert len(edges) == 1
    return set(edges[0]["fault_ids"])


def test_legacy_merge_keeps_the_first_label_and_ml_keeps_the_likely_one() -> None:
    rare_first = stim.DetectorErrorModel("error(0.001) D0 L0\nerror(0.1) D0")
    common_first = stim.DetectorErrorModel("error(0.1) D0\nerror(0.001) D0 L0")
    # pymatching 2.x: order-dependent (this documents the artefact; if it changes, re-audit)
    assert _boundary_label(dm.matching_from_dem(rare_first, "legacy"), 0) == {0}
    assert _boundary_label(dm.matching_from_dem(common_first, "legacy"), 0) == set()
    for dem in (rare_first, common_first):
        assert _boundary_label(dm.matching_from_dem(dem, "ml"), 0) == set()
    (edge,) = dm.merge_dem(rare_first).edges
    assert edge.p == pytest.approx(0.1 + 0.001 - 2 * 0.1 * 0.001)
    assert edge.p_minority == pytest.approx(0.001 * 0.9 / edge.p)


def test_merge_matches_pymatching_on_components_it_drops_or_splits() -> None:
    dem = stim.DetectorErrorModel(
        "error(0.1) D0 D1 D2\nerror(0.05) L0\nerror(0.02) D0 D1 ^ D2 L0\nerror(0.2) D0")
    g = dm.merge_dem(dem)
    assert g.dropped_hyperedges == 1 and g.dropped_undetectable == 1
    legacy = {(u, v): (a["fault_ids"], a["error_probability"])
              for u, v, a in dm.matching_from_dem(dem, "legacy").edges()}
    ml = {(u, v): (a["fault_ids"], a["error_probability"])
          for u, v, a in dm.matching_from_dem(dem, "ml").edges()}
    assert legacy.keys() == ml.keys()
    for k, (f, p) in legacy.items():
        assert ml[k][0] == f
        assert ml[k][1] == pytest.approx(p)


def test_decoder_mode_switch(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv(dm.ENV_VAR, raising=False)
    assert dm.decoder_mode() == "ml"
    monkeypatch.setenv(dm.ENV_VAR, "legacy")
    assert dm.decoder_mode() == "legacy"
    rare_first = stim.DetectorErrorModel("error(0.001) D0 L0\nerror(0.1) D0")
    assert _boundary_label(dm.matching_from_dem(rare_first), 0) == {0}
    assert dm.decoder_mode("ml") == "ml"  # an explicit mode wins
    monkeypatch.setenv(dm.ENV_VAR, "fast")
    with pytest.raises(ValueError, match="decoder mode"):
        dm.decoder_mode()


def test_minimal_d3_reproduction_exact() -> None:
    """d = 3, one round, data Z 6.6e-3 + ZZ 1e-4. Exact (no sampling): pymatching's merge fails
    with 1.98e-2; the corrected graph equals the optimal decoder, 1.357e-3."""
    dem = surface_memory(3, 1, MINIMAL).detector_error_model(decompose_errors=True)
    conflicts = dm.label_conflicts(dem)
    assert sum(c["labels_differ"] for c in conflicts) == 2
    joint = ex.joint_distribution(dem)
    legacy = ex.decoder_failure(dem, dm.matching_from_dem(dem, "legacy"), joint)
    ml = ex.decoder_failure(dem, dm.matching_from_dem(dem, "ml"), joint)
    opt = ex.optimal_failure(joint)
    assert legacy == pytest.approx(1.983e-2, rel=2e-3)
    assert ml == pytest.approx(opt, rel=1e-9)
    assert opt == pytest.approx(1.3566e-3, rel=2e-3)
    assert legacy / ml > 14


@pytest.mark.parametrize("noise", [STANDARD, replace(MINIMAL, p_zz=0.0)])
def test_without_label_conflicts_the_fix_changes_nothing(noise: NoiseParams) -> None:
    dem = surface_memory(3, 2, noise).detector_error_model(decompose_errors=True)
    assert dm.label_conflicts(dem) == []
    joint = ex.joint_distribution(dem)
    legacy = ex.decoder_failure(dem, dm.matching_from_dem(dem, "legacy"), joint)
    ml = ex.decoder_failure(dem, dm.matching_from_dem(dem, "ml"), joint)
    assert ml == pytest.approx(legacy, rel=1e-12)
    assert ml >= ex.optimal_failure(joint) - 1e-15


def test_exact_ml_decoder_bounds_matching_on_island_noise() -> None:
    """Three decoders on the island noise (d = 3, 2 rounds), exactly: the optimal one is a
    lower bound; the corrected matching is within 5 % of it; pymatching's merge is > 3x."""
    dem = surface_memory(3, 2, ISLAND).detector_error_model(decompose_errors=True)
    joint = ex.joint_distribution(dem)
    opt = ex.optimal_failure(joint)
    ml = ex.decoder_failure(dem, dm.matching_from_dem(dem, "ml"), joint)
    legacy = ex.decoder_failure(dem, dm.matching_from_dem(dem, "legacy"), joint)
    assert opt <= ml <= 1.05 * opt
    assert legacy > 3 * opt


def test_exact_distribution_agrees_with_circuit_sampling() -> None:
    """The exact model (DEM) against Stim's circuit sampler, decoded by the same graph."""
    circ = surface_memory(3, 2, ISLAND)
    dem = circ.detector_error_model(decompose_errors=True)
    m = dm.matching_from_dem(dem)
    exact = ex.decoder_failure(dem, m)
    shots = 200_000
    det, obs = circ.compile_detector_sampler(seed=11).sample(shots, separate_observables=True)
    k = int(np.sum(np.any(m.decode_batch(det) != obs, axis=1)))
    sigma = math.sqrt(exact * (1 - exact) / shots)
    assert abs(k / shots - exact) < 4 * sigma


def test_independent_frame_simulator_agrees_with_corrected_stim_at_d3() -> None:
    """Phase IV's frame simulator (own circuit, own graph) against Stim + corrected matching
    and Stim + pymatching's merge, island noise with ZZ, d = 3, 3 rounds."""
    from alphaqchip.phase4.frames import FrameModel, FrameSim

    shots = 40_000
    fr = FrameSim(3, 3, FrameModel(ISLAND)).memory(shots, seed=21)
    circ = surface_memory(3, 3, ISLAND)
    det, obs = circ.compile_detector_sampler(seed=22).sample(shots, separate_observables=True)
    rates = {}
    for mode in ("ml", "legacy"):
        m = dm.matching_from_circuit(circ, mode)
        rates[mode] = float(np.mean(np.any(m.decode_batch(det) != obs, axis=1)))
    frames_shot = fr["errors"] / fr["shots"]
    sigma = math.sqrt(frames_shot / shots + rates["ml"] / shots)  # Poisson, both estimates
    assert abs(frames_shot - rates["ml"]) < 4 * sigma
    assert per_round(rates["legacy"], 3) > 2 * per_round(rates["ml"], 3)
