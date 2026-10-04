"""Shared fixtures. The base suite needs no GPU and no optional heavy dependency."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import pytest

from alphaqchip.architectures import ArchitectureConfig, build_candidate
from alphaqchip.config import AppConfig, load_architecture, load_config
from alphaqchip.core.models import Candidate
from alphaqchip.evaluation.pipeline import Pipeline
from alphaqchip.workflows.evaluate_candidate import build_pipeline

REPO = Path(__file__).resolve().parents[1]
CONFIG_DIR = REPO / "configs"

ALL_ARCHITECTURES = sorted(
    str(p.relative_to(CONFIG_DIR / "architecture").with_suffix(""))
    for p in (CONFIG_DIR / "architecture").rglob("*.yaml")
)


@lru_cache(maxsize=1)
def _app_config() -> AppConfig:
    cfg, _ = load_config([], "local", CONFIG_DIR)
    return cfg


@lru_cache(maxsize=32)
def _architecture(option: str) -> ArchitectureConfig:
    return load_architecture(option, "local", CONFIG_DIR)


@pytest.fixture(scope="session")
def app_config() -> AppConfig:
    return _app_config()


@pytest.fixture(scope="session")
def pipeline(app_config: AppConfig) -> Pipeline:
    return build_pipeline(app_config.physics, app_config.cost, app_config.scaling)


@pytest.fixture
def architecture() -> object:
    return _architecture


def candidate_for(option: str, **overrides: object) -> Candidate:
    return build_candidate(_architecture(option), overrides=overrides or None)


@pytest.fixture(autouse=True)
def _isolated_results(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Never write into the repository's results/ during tests."""
    monkeypatch.setenv("ALPHAQCHIP_RESULTS", str(tmp_path / "results"))
    monkeypatch.setenv("ALPHAQCHIP_SCRATCH", str(tmp_path / "scratch"))
