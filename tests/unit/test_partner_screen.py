"""Partner screen (alphaqchip.strict.partner_screen) and its candidate database."""

from __future__ import annotations

import pytest

from alphaqchip.core.enums import SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.strict.nc60 import Combination, coupling_summary
from alphaqchip.strict.partner_screen import (
    Spec,
    detuning_hz,
    load_candidates,
    min_distance_nm,
    rank_key,
    screen,
)


def _status(checks, criterion):
    return next(c for c in checks if c.criterion.startswith(criterion))


def test_every_candidate_value_states_its_source():
    found = 0
    for key, cand in load_candidates().items():
        assert cand.references or any(isinstance(v, Estimate) for v in cand.__dict__.values()), key
        for name, value in cand.__dict__.items():
            if not isinstance(value, Estimate):
                continue
            found += 1
            prov = value.provenance
            assert prov.source_type is not SourceType.HEURISTIC, (key, name)
            assert not value.contains_toy, (key, name)
            assert prov.reference, (key, name)
    assert found > 40


def test_bulk_sic_defects_meet_coherence_but_not_placement():
    cands = load_candidates()
    for key in ("v_si_4h_sic", "divacancy_pl6_4h_sic"):
        checks = screen(cands[key])
        assert _status(checks, "C1").status == "pass"
        assert _status(checks, "C2").status == "pass"
        assert _status(checks, "C4").status == "fail"
        assert _status(checks, "C3").status == "unknown"  # never measured, never filled in
    # the divacancy's 1.35 GHz splitting allows it within 0.9 nm of the molecule
    assert min_distance_nm(cands["divacancy_pl6_4h_sic"], Spec()) == pytest.approx(0.91, abs=0.02)


def test_screen_detuning_matches_the_builder():
    cands = load_candidates()
    det, dsz = detuning_hz(cands["c_hbn"], Spec())
    combo = Combination(
        design="mol_proc",
        data="electron",
        partner="c_hbn",
        init="optical",
        readout="direct",
        pitch_nm=3.0,
        partner_distance=2.0,
        field_T=0.35,
        temperature_K=250.0,
    )
    summary = coupling_summary(combo)
    assert det == pytest.approx(summary["detuning_pe_hz"], rel=1e-9)
    assert dsz == pytest.approx(summary["partner_delta_sz"], rel=1e-9)


def test_measured_failures_and_hyperfine_lines():
    cands = load_candidates()
    c3 = _status(screen(cands["c_hbn"]), "C3")
    assert c3.status == "fail"
    assert c3.factor == pytest.approx(0.2 / 30.0)  # 30 us against 0.2 us
    pentacene = screen(cands["pentacene_triplet"])
    assert _status(pentacene, "C1").status == "n/a"  # transient partner
    assert _status(pentacene, "C3").status == "fail"  # 24 % error
    assert _status(pentacene, "C5").status == "unknown"  # g not in the sources
    # a 51V hyperfine line of the vanadyl lands within tens of MHz of N@C60
    vo = _status(screen(cands["vo_porphyrin_dimer"]), "C5")
    assert vo.status == "fail"


def test_unknowns_never_rank_above_verified_passes():
    cands = load_candidates()
    ranked = sorted(cands, key=lambda k: rank_key(screen(cands[k])))
    assert ranked.index("divacancy_pl6_4h_sic") < ranked.index("diradicaloid_lombardi2021")
    # V_Si's +1/2 <-> -1/2 line is resonant with N@C60: it fails C5
    assert _status(screen(cands["v_si_4h_sic"]), "C5").status == "fail"
    assert ranked[-1] == "gan_single_spins"  # nothing measured that the spec needs


def test_surface_placement_counts_the_passivation_layer_and_t2_star_is_a_lower_bound():
    cand = load_candidates()["divacancy_pl6_alkene_surface"]
    checks = screen(cand)
    c4 = _status(checks, "C4")
    assert c4.status == "fail"  # 2 + 1 + 0.655 = 3.66 nm > 2.7 nm
    assert c4.factor == pytest.approx(2.7 / 3.655, rel=1e-3)
    c2 = _status(checks, "C2")
    assert c2.status == "unknown"  # T2* = 1 us < 2 us, but the echo T2 is longer
    assert _status(checks, "C1").status == "pass"  # 85 us
