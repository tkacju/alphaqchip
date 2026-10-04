"""Database adapters, tested offline against responses recorded on 2026-10-04."""

import json
from collections.abc import Callable, Mapping
from pathlib import Path

import numpy as np
import pytest
import yaml

from alphaqchip.core.enums import FidelityLevel, SourceType
from alphaqchip.core.estimate import Estimate, estimate_context
from alphaqchip.core.provenance import Provenance
from alphaqchip.databases.catalog import CATALOG, datasets
from alphaqchip.databases.hosts import (
    atom_density_estimate,
    crystal_host_spec,
    density_yaml_snippet,
)
from alphaqchip.databases.http import HttpClient, NetworkError, OfflineCacheMissError, ResponseCache
from alphaqchip.databases.materials_project import (
    MalformedAPIKeyError,
    MaterialsProjectClient,
    MissingAPIKeyError,
    RejectedAPIKeyError,
    legacy_material_id,
    summary_view,
)
from alphaqchip.databases.optimade import OptimadeClient
from alphaqchip.databases.pubchem import (
    ConformerNotAvailableError,
    PubChemClient,
    parse_formula,
    parse_sdf_v2000,
)

FIXTURES = Path(__file__).resolve().parents[1] / "data" / "databases"


class FakeTransport:
    """Routes URLs to canned responses; records requests (URL, headers)."""

    def __init__(self, routes: list[tuple[Callable[[str], bool], tuple[int, str, bytes]]]) -> None:
        self.routes = routes
        self.requests: list[tuple[str, dict[str, str]]] = []

    def get(self, url: str, headers: Mapping[str, str], timeout: float) -> tuple[int, str, bytes]:
        self.requests.append((url, dict(headers)))
        for match, response in self.routes:
            if match(url):
                return response
        return 404, "application/json", b'{"error": "not found"}'


def _json(name: str) -> tuple[int, str, bytes]:
    return 200, "application/json", (FIXTURES / name).read_bytes()


def _mp_client(tmp_path: Path) -> tuple[OptimadeClient, FakeTransport]:
    transport = FakeTransport(
        [
            (lambda u: "mp-66%22" in u, _json("optimade_mp-66.json")),
            (lambda u: "mp-11714%22" in u, _json("optimade_mp-11714.json")),
        ]
    )
    http = HttpClient(cache=ResponseCache(tmp_path / "cache"), transport=transport)
    return OptimadeClient("mp", http=http), transport


def test_optimade_structure_and_density(tmp_path: Path) -> None:
    client, _ = _mp_client(tmp_path)
    diamond, record = client.structure("mp-66")
    assert diamond.formula == "C" and diamond.nsites == 2 and diamond.composition == {"C": 2}
    assert diamond.atom_number_density_per_m3 * 1e-27 == pytest.approx(177.20, abs=0.01)
    assert "_mp_stability" in diamond.extra
    assert record.url == "https://optimade.materialsproject.org/v1/structures/mp-66"
    assert "mp-66" in record.reference and record.entry_last_modified
    sic, _ = client.structure("mp-11714")
    assert sic.atomic_fractions == {"C": 0.5, "Si": 0.5}
    assert sic.atom_number_density_per_m3 * 1e-27 == pytest.approx(96.97, abs=0.01)
    assert sic.xyz_text().startswith("8\nLattice=")


def test_density_estimate_provenance_and_config_round_trip(tmp_path: Path) -> None:
    client, _ = _mp_client(tmp_path)
    st, record = client.structure("mp-66")
    est = atom_density_estimate(st, record)
    assert est.unit == "1/m**3" and not est.contains_toy
    assert est.provenance.source_type is SourceType.SIMULATION
    assert est.provenance.fidelity is FidelityLevel.F3_DFT
    assert est.std() == pytest.approx(0.02 * est.value)
    host = crystal_host_spec(st, record, name="diamond", host="diamond")
    assert host.composition == {"C": 1.0} and host.atom_number_density == est
    block = yaml.safe_load(density_yaml_snippet(st, record))["atom_number_density"]
    parsed = Estimate.model_validate(block, context=estimate_context(Provenance.toy()))
    assert parsed.value == pytest.approx(est.value, rel=1e-6)
    assert parsed.provenance.source_type is SourceType.SIMULATION and not parsed.contains_toy


def test_cache_offline_mode_and_retries(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    calls = {"n": 0}

    def flaky(url: str) -> bool:
        calls["n"] += 1
        return calls["n"] > 1  # first call falls through to the 503 route

    transport = FakeTransport(
        [(flaky, (200, "application/json", b'{"ok": 1}')), (lambda u: True, (503, "", b""))]
    )
    http = HttpClient(cache=ResponseCache(tmp_path), transport=transport, backoff_s=0.0)
    first = http.get("https://example.org/x", {"a": 1})
    assert first.json() == {"ok": 1} and not first.from_cache
    assert len(transport.requests) == 2  # one retry after the 503
    again = http.get("https://example.org/x", {"a": 1})
    assert again.from_cache and len(transport.requests) == 2
    monkeypatch.setenv("ALPHAQCHIP_OFFLINE", "1")
    assert http.get("https://example.org/x", {"a": 1}).from_cache
    with pytest.raises(OfflineCacheMissError):
        http.get("https://example.org/not-cached")
    monkeypatch.delenv("ALPHAQCHIP_OFFLINE")
    with pytest.raises(NetworkError) as err:
        HttpClient(transport=FakeTransport([])).get("https://example.org/missing")
    assert err.value.status == 404


def test_pagination_follows_next_links(tmp_path: Path) -> None:
    def page(ids: list[str], next_url: str | None) -> tuple[int, str, bytes]:
        body = {
            "data": [{"id": i, "type": "structures", "attributes": {"nsites": 1}} for i in ids],
            "meta": {"api_version": "1.2.0"},
            "links": {"next": next_url},
        }
        return 200, "application/json", json.dumps(body).encode()

    transport = FakeTransport(
        [
            (lambda u: "page_offset=2" in u, page(["c"], None)),
            (
                lambda u: "structures?" in u,
                page(["a", "b"], "https://db.example/v1/structures?page_offset=2"),
            ),
        ]
    )
    client = OptimadeClient(
        "custom", base_url="https://db.example", http=HttpClient(transport=transport)
    )
    ids = [st.id for st, _ in client.structures('elements HAS "C"', max_results=10)]
    assert ids == ["a", "b", "c"]
    assert [st.id for st, _ in client.structures('elements HAS "C"', max_results=2)] == ["a", "b"]


def test_materials_project_key_handling(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("MP_API_KEY", raising=False)
    with pytest.raises(MissingAPIKeyError):
        MaterialsProjectClient(http=HttpClient(transport=FakeTransport([]))).summary(["mp-66"])
    body = {"data": [{"material_id": "mp-66", "band_gap": 4.3, "formula_pretty": "C"}], "meta": {}}
    transport = FakeTransport(
        [
            (
                lambda u: "/materials/summary/" in u,
                (200, "application/json", json.dumps(body).encode()),
            )
        ]
    )
    cache_dir = tmp_path / "cache"
    client = MaterialsProjectClient(
        "SECRET-KEY", http=HttpClient(cache=ResponseCache(cache_dir), transport=transport)
    )
    ((doc, record),) = client.summary(["mp-66"])
    assert doc["band_gap"] == 4.3 and record.entry_id == "mp-66"
    url, headers = transport.requests[0]
    assert headers["X-API-KEY"] == "SECRET-KEY" and "SECRET" not in url
    assert all("SECRET" not in p.read_text() for p in cache_dir.rglob("*.json"))
    assert "SECRET" not in record.model_dump_json()


FAKE_KEY = "FAKEKEY0123456789abcdef"


def test_materials_project_key_is_stripped(monkeypatch: pytest.MonkeyPatch) -> None:
    transport = FakeTransport([(lambda u: True, (200, "application/json", b'{"data": []}'))])
    monkeypatch.setenv("MP_API_KEY", f"  {FAKE_KEY}\n")  # pasted with a trailing line break
    MaterialsProjectClient(http=HttpClient(transport=transport)).summary(["mp-149"])
    assert transport.requests[0][1]["X-API-KEY"] == FAKE_KEY


@pytest.mark.parametrize(
    "bad",
    [f"{FAKE_KEY[:8]}\n{FAKE_KEY[8:]}", f"{FAKE_KEY[:8]} {FAKE_KEY[8:]}", f"{FAKE_KEY}\u00e9"],
)
def test_materials_project_malformed_key_is_refused_unseen(bad: str) -> None:
    transport = FakeTransport([])
    with pytest.raises(MalformedAPIKeyError) as info:
        MaterialsProjectClient(bad, http=HttpClient(transport=transport)).summary(["mp-149"])
    assert FAKE_KEY[:8] not in str(info.value) and FAKE_KEY[8:] not in str(info.value)
    assert transport.requests == []


def test_materials_project_rejected_key_is_explained() -> None:
    body = b'{"message":"Invalid authentication credentials"}'
    transport = FakeTransport([(lambda u: True, (401, "application/json", body))])
    with pytest.raises(RejectedAPIKeyError) as info:
        MaterialsProjectClient(FAKE_KEY, http=HttpClient(transport=transport)).summary(["mp-149"])
    assert "HTTP 401" in str(info.value) and "newest key" in str(info.value)
    assert FAKE_KEY not in str(info.value)


class RaisingTransport:
    """Behaves like http.client, which quotes an invalid header value in its error."""

    def get(self, url: str, headers: Mapping[str, str], timeout: float) -> tuple[int, str, bytes]:
        raise ValueError(f"Invalid header value {headers['X-API-KEY'].encode()!r}")


def test_http_client_never_echoes_credential_headers() -> None:
    transport = FakeTransport([])
    with pytest.raises(NetworkError) as info:
        HttpClient(transport=transport).get(
            "https://db.example/x", headers={"X-API-KEY": f"{FAKE_KEY}\n"}
        )
    assert "X-API-KEY" in str(info.value) and FAKE_KEY not in str(info.value)
    assert transport.requests == []  # refused before sending

    with pytest.raises(NetworkError) as info:
        HttpClient(transport=RaisingTransport()).get(
            "https://db.example/x", headers={"X-API-KEY": FAKE_KEY}
        )
    assert FAKE_KEY not in str(info.value) and "<X-API-KEY redacted>" in str(info.value)
    assert info.value.__cause__ is None and info.value.__suppress_context__

    echo = FakeTransport(
        [(lambda u: True, (401, "application/json", f'"bad key {FAKE_KEY}"'.encode()))]
    )
    with pytest.raises(NetworkError) as info:
        HttpClient(transport=echo).get("https://db.example/x", headers={"X-API-KEY": FAKE_KEY})
    assert info.value.status == 401 and FAKE_KEY not in str(info.value)


def test_pubchem_compound_and_conformer(tmp_path: Path) -> None:
    transport = FakeTransport(
        [
            (lambda u: "/name/ammonia/property/" in u, _json("pubchem_ammonia_properties.json")),
            (
                lambda u: "/cid/222/record/SDF" in u,
                (200, "chemical/x-mdl-sdfile", (FIXTURES / "pubchem_cid222_3d.sdf").read_bytes()),
            ),
        ]
    )
    client = PubChemClient(http=HttpClient(cache=ResponseCache(tmp_path), transport=transport))
    compound, record = client.compound("ammonia")
    assert compound.cid == 222 and compound.composition == {"H": 3.0, "N": 1.0}
    assert compound.inchikey == "QGZKDVFQNNGYKY-UHFFFAOYSA-N" and record.entry_id == "CID 222"
    geometry, geo_record = client.conformer_3d(222)
    assert geometry.symbols == ["N", "H", "H", "H"]
    assert "force field" in (geo_record.level_of_theory or "")
    with pytest.raises(ConformerNotAvailableError):
        client.conformer_3d(123591)  # C60: PubChem offers no 3D conformer (HTTP 404)


def test_formula_and_sdf_parsers() -> None:
    assert parse_formula("C8H10N4O2") == {"C": 8.0, "H": 10.0, "N": 4.0, "O": 2.0}
    assert parse_formula("C2H3O2-") == {"C": 2.0, "H": 3.0, "O": 2.0}
    assert parse_formula("C60") == {"C": 60.0}
    symbols, positions = parse_sdf_v2000((FIXTURES / "pubchem_cid222_3d.sdf").read_text())
    assert len(symbols) == 4 and np.allclose(positions[0], (0.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="V2000"):
        parse_sdf_v2000("not\na\nmolfile\n")


def test_catalog_integrity() -> None:
    keys = [d.key for d in CATALOG]
    assert len(keys) == len(set(keys))
    assert all(d.licence for d in CATALOG)
    assert {d.key for d in datasets("high")} == {"materials_project", "cod", "mptrj", "omat24"}
    assert all(d.relevance in {"high", "medium", "low"} for d in datasets())


def test_label_consistency_guard() -> None:
    from alphaqchip.atomistics.datasets import (
        DatasetManifest,
        LabelMismatchError,
        LabelSource,
        check_label_consistency,
        element_subset,
    )

    def manifest(name: str, functional: str) -> DatasetManifest:
        return DatasetManifest(
            name=name,
            files=[f"{name}.extxyz"],
            intended_use="test",
            labels=LabelSource(method="dft", code="X", functional=functional),
            provenance=Provenance.toy(),
        )

    check_label_consistency([manifest("a", "PBE"), manifest("b", "PBE")])
    with pytest.raises(LabelMismatchError):
        check_label_consistency([manifest("a", "PBE"), manifest("b", "r2SCAN")])
    check_label_consistency([manifest("a", "PBE"), manifest("b", "r2SCAN")], allow_mixed=True)

    class Frame:
        def __init__(self, symbols: list[str]) -> None:
            self.symbols = symbols

        def get_chemical_symbols(self) -> list[str]:
            return self.symbols

    frames = [Frame(["C", "N"]), Frame(["C", "O"]), Frame(["C"])]
    assert len(element_subset(frames, {"C", "N"})) == 2
    assert len(element_subset(frames, {"C", "N"}, max_frames=1)) == 1


def test_cli_db_works_offline_from_cache(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    from alphaqchip.cli.main import main

    cache_dir = tmp_path / "dbcache"
    monkeypatch.setenv("ALPHAQCHIP_DB_CACHE", str(cache_dir))
    client, _ = _mp_client(tmp_path)
    client.http.cache = ResponseCache(cache_dir)
    client.structure("mp-66")  # populate the cache through the fake transport
    monkeypatch.setenv("ALPHAQCHIP_OFFLINE", "1")
    assert main(["db", "structure", "mp:mp-66", "--yaml"]) == 0
    out = capsys.readouterr().out
    assert "atom_number_density" in out and "1.772015e+29" in out
    assert main(["db", "structure", "mp:mp-149"]) == 3  # not cached -> clean offline error
    assert main(["db", "datasets", "--relevance", "high"]) == 0


def test_legacy_material_id() -> None:
    assert legacy_material_id("mp-aaaaaaft") == "mp-149"  # live API, 2026-10-04
    assert legacy_material_id("mp-149") is None


def test_summary_view_gives_every_number_a_unit() -> None:
    """Live MP API response for mp-149 (recorded 2026-10-04)."""
    body = (FIXTURES / "mp_api_summary_mp-149.json").read_bytes()
    transport = FakeTransport([(lambda u: True, (200, "application/json", body))])
    client = MaterialsProjectClient(FAKE_KEY, http=HttpClient(transport=transport))
    ((doc, record),) = client.summary(["mp-149"])
    view = summary_view({**doc, "mystery": 1.5}, record)
    assert view["material_id"] == "mp-aaaaaaft" and view["legacy_material_id"] == "mp-149"
    assert view["band_gap"] == {"value": doc["band_gap"], "unit": "eV"}
    assert view["density"]["unit"] == "g/cm**3" and view["volume"]["unit"] == "angstrom**3"
    assert view["formation_energy_per_atom"]["unit"] == "eV/atom"
    assert view["nsites"] == 2 and view["symmetry"]["number"] == 227
    assert view["symmetry"]["symprec"]["unit"] == "angstrom"
    assert view["mystery"]["unit"] is None  # uncatalogued numbers are flagged, not unitless
    assert str(view["database_version"]).startswith("Materials Project API 0.87")


def test_health_checks_report_instead_of_raising(monkeypatch: pytest.MonkeyPatch) -> None:
    from alphaqchip.databases.health import check_materials_project_api, check_optimade

    info = (200, "application/json", b'{"meta": {"api_version": "1.1.0"}}')
    up = FakeTransport(
        [
            (lambda u: "/v1/info" in u, info),
            (lambda u: "/structures" in u, _json("optimade_mp-66.json")),
        ]
    )
    result = check_optimade("mp", http=HttpClient(transport=up))
    assert result.status == "ok" and "OPTIMADE 1.1.0" in result.detail
    down = FakeTransport([(lambda u: True, (502, "text/html", b"bad gateway"))])
    failed = check_optimade("mp", http=HttpClient(transport=down, retries=0))
    assert failed.status == "failed" and failed.detail.startswith("HTTP 502")
    monkeypatch.delenv("MP_API_KEY", raising=False)
    assert check_materials_project_api(http=HttpClient(transport=down)).status == "skipped"

    class Slow:
        def get(
            self, url: str, headers: Mapping[str, str], timeout: float
        ) -> tuple[int, str, bytes]:
            raise TimeoutError("The read operation timed out")

    slow = check_optimade("oqmd", http=HttpClient(transport=Slow(), retries=0))
    assert slow.detail == "TimeoutError: The read operation timed out"


def test_retired_provider_is_explained() -> None:
    with pytest.raises(KeyError, match="retired"):
        OptimadeClient("cmr")


def test_duplicate_elements_are_normalised() -> None:
    """JARVIS lists one element per site; the client keeps sorted unique elements."""
    entry = {
        "id": "dft_3d_JVASP-1002",
        "type": "structures",
        "attributes": {"elements": ["Si", "Si"], "species_at_sites": ["Si", "Si"], "nsites": 2},
    }
    body = json.dumps({"data": [entry], "meta": {}}).encode()
    transport = FakeTransport([(lambda u: True, (200, "application/json", body))])
    client = OptimadeClient("jarvis", http=HttpClient(transport=transport))
    ((st, _),) = client.structures('chemical_formula_reduced="Si"', max_results=1)
    assert st.elements == ["Si"] and st.composition == {"Si": 2}


def test_health_check_counts_an_empty_answer_as_failure() -> None:
    from alphaqchip.databases.health import check_optimade

    info = (200, "application/json", b'{"meta": {"api_version": "1.1.0"}}')
    empty = (200, "application/json", b'{"data": [], "meta": {}}')
    transport = FakeTransport([(lambda u: "/v1/info" in u, info), (lambda u: True, empty)])
    result = check_optimade("jarvis", http=HttpClient(transport=transport))
    assert result.status == "failed" and "returned no entries" in result.detail
    assert "chemical_formula_reduced" in result.detail  # provider-specific check query
