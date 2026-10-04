import json
from pathlib import Path

import pytest

from alphaqchip.cli.main import main
from tests.conftest import CONFIG_DIR

BASE = ["--config-dir", str(CONFIG_DIR)]


def test_evaluate_writes_run_record(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    code = main(
        [
            *BASE,
            "evaluate",
            "architecture=fullerene/full_15n_c60",
            "temperature=300",
            "sampling.n_samples=32",
            f"paths.results={tmp_path}",
            "--scan-distances",
            "3,5",
        ]
    )
    out = capsys.readouterr().out
    assert code == 0
    assert "TOY / NOT EXPERIMENTAL DATA" in out
    assert "INFEASIBLE" in out
    records = list(tmp_path.glob("runs/*/run_record.json"))
    assert len(records) == 1
    record = json.loads(records[0].read_text())
    assert record["status"] == "completed" and record["contains_toy"] is True
    assert record["config_hash"] and record["environment"]["code_fingerprint"]
    assert {a["name"] for a in record["artifacts"]} >= {
        "candidate.json",
        "evaluation.json",
        "evaluations.parquet",
    }


def test_slurm_generate(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    out_file = tmp_path / "job.sbatch"
    code = main([*BASE, "slurm-generate", "experiment=nequip_fullerene", "--output", str(out_file)])
    assert code == 0
    text = out_file.read_text()
    assert "#SBATCH --gpus-per-node=1" in text and "nequip-train" in text
    assert "requires_data" in capsys.readouterr().err


def test_slurm_generate_needs_experiment(capsys: pytest.CaptureFixture[str]) -> None:
    assert main([*BASE, "slurm-generate"]) == 2
    assert "choose an experiment" in capsys.readouterr().err


def test_list_and_show_config(capsys: pytest.CaptureFixture[str]) -> None:
    assert main([*BASE, "list", "architectures"]) == 0
    assert "hybrid/fullerene_sic" in capsys.readouterr().out
    assert main([*BASE, "show-config", "architecture=diamond/nv_like"]) == 0
    assert "diamond_color_center_site" in capsys.readouterr().out


def test_bad_override_returns_config_error(capsys: pytest.CaptureFixture[str]) -> None:
    assert main([*BASE, "--no-write", "evaluate", "architecture=does/not_exist"]) != 0


FAKE_KEY = "FAKEKEY0123456789abcdef"


def test_malformed_api_key_is_reported_without_its_value(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("MP_API_KEY", f"{FAKE_KEY[:8]}\n{FAKE_KEY[8:]}")
    monkeypatch.setenv("ALPHAQCHIP_DB_CACHE", str(tmp_path))
    monkeypatch.setenv("ALPHAQCHIP_OFFLINE", "1")
    assert main(["db", "mp-summary", "mp-149"]) == 3
    err = capsys.readouterr().err
    assert "MP_API_KEY contains" in err and FAKE_KEY[:8] not in err and FAKE_KEY[8:] not in err


def test_unexpected_errors_and_tracebacks_are_redacted(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    from alphaqchip.databases.materials_project import MaterialsProjectClient

    def leak(self: object, *args: object, **kwargs: object) -> None:
        raise ValueError(f"Invalid header value {(FAKE_KEY + chr(10)).encode()!r}")

    monkeypatch.setenv("MP_API_KEY", FAKE_KEY)
    monkeypatch.setattr(MaterialsProjectClient, "summary", leak)
    assert main(["--debug", "db", "mp-summary", "mp-149"]) == 1
    err = capsys.readouterr().err
    assert "Traceback" in err and "<MP_API_KEY redacted>" in err and FAKE_KEY not in err


def _cache_mp_149(cache_dir: Path) -> None:
    from datetime import UTC, datetime

    from alphaqchip.databases.http import HttpResponse, ResponseCache, build_url
    from alphaqchip.databases.materials_project import BASE_URL, DEFAULT_SUMMARY_FIELDS

    url = build_url(
        f"{BASE_URL}/materials/summary/",
        {"material_ids": "mp-149", "_fields": ",".join(DEFAULT_SUMMARY_FIELDS)},
    )
    body = (Path(__file__).parents[1] / "data/databases/mp_api_summary_mp-149.json").read_bytes()
    ResponseCache(cache_dir).put(
        HttpResponse(url, 200, "application/json", body, datetime.now(UTC))
    )


def test_mp_summary_prints_units_and_both_ids(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _cache_mp_149(tmp_path)
    monkeypatch.setenv("MP_API_KEY", FAKE_KEY)
    monkeypatch.setenv("ALPHAQCHIP_DB_CACHE", str(tmp_path))
    monkeypatch.setenv("ALPHAQCHIP_OFFLINE", "1")  # the recorded live response, no network
    assert main(["db", "mp-summary", "mp-149"]) == 0
    out = capsys.readouterr().out
    assert "mp-149  (Materials Project ID mp-aaaaaaft)" in out
    for text in ("0.6103 eV", "2.313 g/cm³", "40.33 Å³", "0 eV/atom", "Fd-3m (No. 227), cubic"):
        assert text in out, text
    assert main(["db", "mp-summary", "mp-149", "--json"]) == 0
    (view,) = json.loads(capsys.readouterr().out)
    assert view["band_gap"]["unit"] == "eV" and view["legacy_material_id"] == "mp-149"


def test_db_check_rejects_unknown_provider() -> None:
    with pytest.raises(SystemExit, match="unknown OPTIMADE provider"):
        main(["db", "check", "no-such-provider"])
