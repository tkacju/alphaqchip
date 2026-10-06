"""Literature-sourced seeds: every sourced value is referenced and matches its source."""

from __future__ import annotations

import pytest

from alphaqchip.core.enums import SourceType
from tests.conftest import ALL_ARCHITECTURES, candidate_for

SOURCED = {SourceType.EXPERIMENT, SourceType.LITERATURE}


@pytest.mark.parametrize("option", ALL_ARCHITECTURES)
def test_sourced_values_always_carry_a_reference(option: str) -> None:
    for path, est in candidate_for(option).iter_estimates():
        if est.provenance.source_type in SOURCED:
            assert est.provenance.reference, f"{option}: {path} has no reference"


def test_nv_literature_values_match_their_sources() -> None:
    cand = candidate_for("diamond/nv_literature")
    e = cand.component("e")
    assert e.coherence is not None and e.spin is not None
    assert e.coherence.T1.magnitude("ms") == pytest.approx(6.0)  # Jarmola 2012, 300 K
    assert e.coherence.T2_hahn.magnitude("ms") == pytest.approx(0.65)  # Mizuochi 2009, 1.1 %
    assert e.coherence.T2_star.magnitude("us") == pytest.approx(1.68)  # Rong 2015
    assert e.spin.zfs_D.magnitude("GHz") == pytest.approx(2.872)  # Felton 2009
    assert cand.coupling("hf").strength.magnitude("MHz") == pytest.approx(2.14)  # 14N A_par
    assert cand.coupling("link").strength.magnitude("kHz") == pytest.approx(4.93)  # Dolde 2013
    assert cand.conditions.magnetic_field.magnitude("T") == pytest.approx(0.161)  # Dreau 2013
    sourced = [est for _, est in cand.iter_estimates() if est.provenance.source_type in SOURCED]
    assert len(sourced) >= 12
    assert cand.contains_toy  # fabrication, cost and scale-out are still toy
