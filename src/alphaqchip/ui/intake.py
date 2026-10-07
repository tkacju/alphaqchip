"""Campaign intake: what the UI form may ask for, validated, and the CLI call it becomes.

Every value is a whitelisted choice or a bounded number, and the CLI runs from an
argument list (no shell), so a request can only start the campaigns the form
describes. ``None`` keeps the preset's own value.
"""

from __future__ import annotations

import re
import shlex
import sys
from collections.abc import Iterable
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import OptimizationTarget

PRESETS = ("smoke", "room_temperature", "real_data")
RUN_ID = re.compile(r"^\d{8}T\d{6}Z-[A-Za-z0-9_-]+$")
PLATFORM_KEY = re.compile(r"^[A-Za-z][A-Za-z0-9_]*$")


class IntakeError(ValueError):
    """The form asks for something the UI does not allow."""


class Intake(BaseModel):
    model_config = ConfigDict(extra="forbid")

    preset: Literal["smoke", "room_temperature", "real_data"] = "smoke"
    action: Literal["plan", "run"] = "run"
    target: OptimizationTarget | None = None
    temperature_k: float | None = Field(default=None, ge=200.0, le=400.0)
    population: int | None = Field(default=None, ge=12, le=512)
    generations: int | None = Field(default=None, ge=1, le=200)
    n_samples: int | None = Field(default=None, ge=16, le=4096)
    workers: int = Field(default=2, ge=1, le=8)
    top_k: int | None = Field(default=None, ge=1, le=50)
    per_class: int | None = Field(default=None, ge=1, le=10)
    mode: Literal["pareto", "rank"] | None = None
    platforms: list[str] | None = Field(
        default=None, description="limit the finalists to these platforms; [] any, None preset"
    )
    gpu: Literal["auto", "yes", "no"] = "auto"
    hpc: bool = False
    escalate_samples: int | None = Field(default=None, ge=16, le=4096)
    reuse_runs: list[str] = Field(
        default_factory=list, description="search run ids to merge instead of screening again"
    )


def _quoted(value: str) -> str:
    """A Hydra single-quoted string (paths may contain spaces)."""
    if "'" in value or "\\" in value:
        raise IntakeError(f"unsupported character in {value!r}")
    return f"'{value}'"


def campaign_overrides(
    intake: Intake,
    *,
    results: Path,
    platforms: Iterable[str],
    preset_screen: Iterable[str] = (),
) -> list[str]:
    """Hydra overrides of ``alphaqchip campaign`` for ``intake``.

    ``platforms`` are the keys the discovery library offers; ``preset_screen`` the
    preset's own screen overrides, which the intake's values replace key by key.
    """
    allowed = set(platforms)
    overrides = [f"campaign={intake.preset}"]

    screen: dict[str, str] = {}
    for item in preset_screen:
        name, _, raw = str(item).partition("=")
        screen[name] = raw
    search_values: list[tuple[str, object]] = [
        ("search.target", intake.target.value if intake.target else None),
        ("search.scenario_temperature", intake.temperature_k),
        ("search.population_size", intake.population),
        ("search.generations", intake.generations),
        ("search.n_samples", intake.n_samples),
        ("search.workers", intake.workers),
    ]
    for name, value in search_values:
        if value is not None:
            screen[name] = f"{value:g}" if isinstance(value, float) else str(value)
    items = ",".join(_quoted(f"{k}={v}") for k, v in screen.items())
    overrides.append(f"campaign.screen.overrides=[{items}]")

    if intake.reuse_runs:
        runs_dir = (results / "runs").resolve()
        paths = []
        for run_id in intake.reuse_runs:
            path = (runs_dir / run_id).resolve()
            if (
                not RUN_ID.match(run_id)
                or "-search-" not in run_id
                or path.parent != runs_dir
                or not (path / "evaluations.parquet").is_file()
            ):
                raise IntakeError(f"no search run {run_id!r} with evaluations in {runs_dir}")
            paths.append(_quoted(str(path)))
        overrides.append("campaign.screen.runs=[" + ",".join(paths) + "]")

    if intake.platforms is not None:
        unknown = [p for p in intake.platforms if p not in allowed or not PLATFORM_KEY.match(p)]
        if unknown:
            raise IntakeError(f"unknown platforms: {', '.join(map(str, unknown))}")
        overrides.append("campaign.select.platforms=[" + ",".join(intake.platforms) + "]")
    select_values: list[tuple[str, object]] = [
        ("campaign.select.top_k", intake.top_k),
        ("campaign.select.per_class", intake.per_class),
        ("campaign.select.mode", intake.mode),
        ("campaign.escalate.n_samples", intake.escalate_samples),
    ]
    for name, value in select_values:
        if value is not None:
            overrides.append(f"{name}={value}")
    overrides += [
        f"campaign.resources.gpu={intake.gpu}",
        f"campaign.resources.hpc={'true' if intake.hpc else 'false'}",
    ]
    return overrides


def campaign_argv(intake: Intake, overrides: list[str], profile: str = "local") -> list[str]:
    """The CLI call (this interpreter, no shell)."""
    return [
        sys.executable,
        "-m",
        "alphaqchip.cli.main",
        "--profile",
        profile,
        "campaign",
        intake.action,
        *overrides,
    ]


def _shell_word(arg: str) -> str:
    """Shell quoting that stays readable for Hydra lists (``"x=['a','b']"``)."""
    if shlex.quote(arg) == arg:
        return arg
    if not any(c in arg for c in '"$`\\!'):
        return f'"{arg}"'
    return shlex.quote(arg)


def display_command(argv: list[str]) -> str:
    """``argv`` as the user would type it in a shell (``alphaqchip ...``)."""
    return " ".join(_shell_word(a) for a in ["alphaqchip", *argv[3:]])
