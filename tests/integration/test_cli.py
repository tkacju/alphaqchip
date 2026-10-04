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
