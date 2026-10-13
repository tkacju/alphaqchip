"""Tests of the claim registry and the evidence-coverage check (Experimental Gate 0, WS1)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from alphaqchip import registry as rg

ROOT = Path(__file__).resolve().parents[2]
BROWN_T2N = ("configs/architecture/fullerene/n15_c60_literature.yaml"
             "#params.nuclear.coherence.T2_hahn")


def test_registry_is_valid_and_fully_covered() -> None:
    reg = rg.load()
    assert rg.validate(reg) == []
    cov = rg.coverage(reg.parameters)
    assert cov["unacknowledged"] == []
    assert cov["missing_evidence"] == []


def test_the_brown_2011_omission_would_be_flagged() -> None:
    """Phases II-III declared the nitrogen T2 unmeasured (hypothesis H2) although the
    library held Brown 2011 (135 ms at 10 K). Declared that way, the check must find it."""
    h2 = rg.Parameter(id="P-H2-AS-IN-PHASE2", quantity="nitrogen nuclear T2 for storage",
                      system="N@C60 island", status="missing",
                      search=(("nuclear", "t2_hahn"),))
    found = rg.coverage([h2])["unacknowledged"]
    assert BROWN_T2N in {f.record for f in found}
    rec = next(f for f in found if f.record == BROWN_T2N)
    assert rec.value == 135 and "Brown" in (rec.reference or "")
    acked = h2.model_copy(update={"acknowledged": (
        rg.Ack(record=BROWN_T2N, why_not_sufficient="pristine 15N, not the derivative"),)})
    assert BROWN_T2N not in {f.record for f in rg.coverage([acked])["unacknowledged"]}


def test_qualitative_records_are_indexed() -> None:
    ids = {r.rid for r in rg.evidence_index()}
    assert {"nv.memory.protected_pair.reiserer", "nc60.single_molecule_readout"} <= ids


def _claim(**kw: object) -> rg.Claim:
    base = {"id": "X-TEST-1", "statement": "s", "program": "phase4", "kind": "simulation",
            "specimen": "x", "code": ("src/alphaqchip/registry.py",),
            "outputs": ("configs/registry/claims.yaml",), "status": "valid"}
    return rg.Claim.model_validate({**base, **kw})


def _validate(*claims: rg.Claim) -> list[str]:
    reg = rg.load()
    return rg.validate(reg.model_copy(update={"claims": (*reg.claims, *claims)}))


def test_project_claims_cannot_be_measurements() -> None:
    assert any("cannot be a measurement" in e for e in _validate(_claim(kind="measurement")))


def test_external_review_needs_a_review_file() -> None:
    errs = _validate(_claim(independent_check="external_review"))
    assert any("external review needs review_files" in e for e in errs)
    errs = _validate(_claim(independent_check="external_review",
                            review_files=("docs/experimental_gate0/reviews/none.md",)))
    assert any("review file" in e for e in errs)


def test_no_claim_shows_an_external_review_while_the_gate_is_open() -> None:
    reviews = ROOT / "docs" / "experimental_gate0" / "reviews"
    returned = [p for p in reviews.glob("*.md") if p.name not in ("README.md", "TEMPLATE.md")]
    if not returned:
        assert all(c.independent_check != "external_review" for c in rg.load().claims)


def test_supersession_needs_a_successor_and_no_cycles() -> None:
    assert any("needs superseded_by" in e for e in _validate(_claim(status="superseded")))
    a = _claim(id="X-TEST-A", status="superseded", superseded_by=("X-TEST-B",))
    b = _claim(id="X-TEST-B", status="superseded", superseded_by=("X-TEST-A",))
    assert any("cycle" in e for e in _validate(a, b))


def test_broken_links_are_reported() -> None:
    errs = _validate(_claim(outputs=("docs/experimental_gate0/data/reproduction.json#nope",)))
    assert any("key nope not found" in e for e in errs)
    errs = _validate(_claim(documents=("docs/does_not_exist.md",)))
    assert any("does not exist" in e for e in errs)


def test_commits_match_history_when_available() -> None:
    mism = rg.commit_mismatches(rg.load())
    if mism is None:
        pytest.skip("shallow checkout: no history")
    assert mism == []


def test_specimen_registry_never_claims_access() -> None:
    data = yaml.safe_load((ROOT / "configs" / "registry" / "specimens.yaml").read_text())
    for s in data["specimens"]:
        assert isinstance(s["exists"], bool)
        assert "confirmed" not in s["supply_status"].lower()
        if not s["exists"]:
            assert s["measured"] == []
