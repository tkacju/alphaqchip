"""Live checks against the real services (deselected by default; run with ``pytest -m network``)."""

from pathlib import Path

import pytest

from alphaqchip.databases.http import HttpClient, ResponseCache
from alphaqchip.databases.optimade import OptimadeClient
from alphaqchip.databases.pubchem import PubChemClient

pytestmark = pytest.mark.network


def test_materials_project_optimade_live(tmp_path: Path) -> None:
    client = OptimadeClient("mp", http=HttpClient(cache=ResponseCache(tmp_path), retries=1))
    diamond, record = client.structure("mp-66", refresh=True)
    assert diamond.atom_number_density_per_m3 * 1e-27 == pytest.approx(177.2, rel=0.02)
    assert not record.from_cache


def test_pubchem_live(tmp_path: Path) -> None:
    client = PubChemClient(
        http=HttpClient(cache=ResponseCache(tmp_path), retries=1, min_interval_s=0.25)
    )
    compound, _ = client.compound("buckminsterfullerene", refresh=True)
    assert compound.cid == 123591 and compound.formula == "C60"


def test_optimade_providers_answer_live() -> None:
    """Providers that answered on 2026-10-04 (alexandria-pbe was failing on their side)."""
    from alphaqchip.databases.health import check_all

    core = ["mp", "alexandria-pbesol", "cod", "nomad", "jarvis", "aflow", "twodmatpedia"]
    results = {r.service: r for r in check_all(core, timeout=30)}
    failed = {k: r.detail for k, r in results.items() if r.status == "failed"}
    assert not failed, failed
