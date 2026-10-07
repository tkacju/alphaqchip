"""Campaign run records under ``<results>/runs``, read for the UI.

Run directories are the source of truth: ``campaign.json`` (summary, workload plan,
data needs), ``report.md`` and ``dossiers/NN.json``. Ids are checked against a
pattern and resolved inside the runs directory, so a request cannot reach other
files.
"""

from __future__ import annotations

import json
import math
from datetime import datetime
from pathlib import Path
from typing import Any

from alphaqchip.ui.intake import RUN_ID


class NotFoundError(LookupError):
    pass


def runs_dir(results: Path) -> Path:
    return (results / "runs").resolve()


def _created(run_id: str) -> str:
    try:
        stamp = datetime.strptime(run_id[:16], "%Y%m%dT%H%M%SZ")
    except ValueError:
        return ""
    return stamp.strftime("%Y-%m-%dT%H:%M:%SZ")


def _read_json(path: Path) -> Any:
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise NotFoundError(f"{path.name} unreadable") from exc


def resolve_run(results: Path, run_id: str) -> Path:
    root = runs_dir(results)
    path = (root / run_id).resolve()
    if not RUN_ID.match(run_id) or path.parent != root or not (path / "campaign.json").is_file():
        raise NotFoundError(f"no campaign run {run_id!r}")
    return path


def _best_scale(finalists: list[dict[str, Any]]) -> float | None:
    scales = [
        f.get("metrics", {}).get("circuit_threshold_scale")
        for f in finalists
        if isinstance(f.get("metrics", {}).get("circuit_threshold_scale"), int | float)
    ]
    finite = [s for s in scales if s is not None and math.isfinite(s)]
    return max(finite) if finite else None


def list_campaigns(results: Path) -> list[dict[str, Any]]:
    """Campaign runs, newest first."""
    root = runs_dir(results)
    if not root.is_dir():
        return []
    out = []
    for path in sorted(root.glob("*-campaign-*"), reverse=True):
        if not RUN_ID.match(path.name) or not (path / "campaign.json").is_file():
            continue
        try:
            summary = _read_json(path / "campaign.json")
        except NotFoundError:
            continue
        finalists = summary.get("finalists", [])
        campaign = summary.get("campaign", {})
        out.append(
            {
                "id": path.name,
                "created": _created(path.name),
                "action": "run" if "-campaign-run-" in path.name else "plan",
                "name": campaign.get("name") or path.name.split("-campaign-")[-1],
                "description": campaign.get("description", ""),
                "contains_toy": summary.get("contains_toy", True),
                "screen": summary.get("screen", {}),
                "finalists": len(finalists),
                "best_circuit_threshold_scale": _best_scale(finalists),
            }
        )
    return out


def load_campaign(results: Path, run_id: str) -> dict[str, Any]:
    """Everything the run views show; screen runs under ``results`` can be reused."""
    path = resolve_run(results, run_id)
    summary = dict(_read_json(path / "campaign.json"))
    root = runs_dir(results)
    summary["id"] = run_id
    summary["created"] = _created(run_id)
    summary["action"] = "run" if "-campaign-run-" in run_id else "plan"
    summary["screen_run_ids"] = [
        Path(r).name
        for r in summary.get("runs", [])
        if Path(r).resolve().parent == root and (Path(r) / "evaluations.parquet").is_file()
    ]
    report = path / "report.md"
    summary["report"] = report.read_text() if report.is_file() else ""
    return summary


def load_dossier(results: Path, run_id: str, index: int) -> dict[str, Any]:
    path = resolve_run(results, run_id) / "dossiers" / f"{index:02d}.json"
    if not 1 <= index <= 999 or not path.is_file():
        raise NotFoundError(f"no dossier {index} in {run_id}")
    data = _read_json(path)
    return data if isinstance(data, dict) else {}


def search_runs(results: Path) -> list[str]:
    """Search runs with an evaluation table (screens that a campaign can merge)."""
    root = runs_dir(results)
    if not root.is_dir():
        return []
    return [
        p.name
        for p in sorted(root.glob("*-search-*"), reverse=True)
        if RUN_ID.match(p.name) and (p / "evaluations.parquet").is_file()
    ]
