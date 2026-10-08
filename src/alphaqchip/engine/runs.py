"""Engine runs: a decision, the route it executes and the result, recorded as JSON.

Runs execute in a background thread of the UI process, one at a time (they use most of
a laptop's CPU or GPU while they last). Each record holds the full decision, so a
result can always be traced to the routes that were considered and why one was chosen.
"""

from __future__ import annotations

import json
import math
import secrets
import threading
import time
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from alphaqchip.core.redaction import redact_environment
from alphaqchip.engine.core import COMPUTE, Decision, Environment, Route, UseCase


class EngineBusyError(RuntimeError):
    """Another run is still executing."""


def _now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def _finite(obj: Any) -> Any:
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {str(k): _finite(v) for k, v in obj.items()}
    if isinstance(obj, list | tuple):
        return [_finite(v) for v in obj]
    return obj


@dataclass
class EngineRun:
    id: str
    usecase: str
    title: str
    route: str
    method: str
    resource: str
    emulated: bool
    started: str
    decision: dict[str, Any]
    status: str = "running"  # running | finished | failed
    finished: str | None = None
    seconds: float | None = None
    result: dict[str, Any] = field(default_factory=dict)
    error: str = ""


class EngineRuns:
    def __init__(self, root: Path) -> None:
        self.root = root
        self._runs: dict[str, EngineRun] = {}
        self._lock = threading.Lock()
        self._load()

    def _path(self, run_id: str) -> Path:
        return self.root / f"{run_id}.json"

    def _load(self) -> None:
        if not self.root.is_dir():
            return
        for path in sorted(self.root.glob("*.json"))[-50:]:
            try:
                run = EngineRun(**json.loads(path.read_text()))
            except (OSError, json.JSONDecodeError, TypeError):
                continue
            if run.status == "running":
                run.status, run.error = "failed", "the UI stopped during the run"
            self._runs[run.id] = run

    def _save(self, run: EngineRun) -> None:
        self.root.mkdir(parents=True, exist_ok=True)
        path = self._path(run.id)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(_finite(asdict(run)), indent=2, allow_nan=False))
        tmp.replace(path)

    def start(
        self, usecase: UseCase, decision: Decision, route: Route, env: Environment
    ) -> EngineRun:
        with self._lock:
            if any(r.status == "running" for r in self._runs.values()):
                raise EngineBusyError("a run is still executing; wait for it to finish")
            run_id = f"{datetime.now(UTC):%Y%m%dT%H%M%SZ}-{secrets.token_hex(3)}"
            run = EngineRun(
                run_id,
                usecase.id,
                usecase.title,
                route.id,
                route.method,
                route.resource.value,
                route.emulates is not None,
                _now(),
                decision.to_dict(),
            )
            self._runs[run_id] = run
            self._save(run)
        threading.Thread(
            target=self._execute, args=(run, usecase, decision, route, env), daemon=True
        ).start()
        return run

    def _execute(
        self, run: EngineRun, usecase: UseCase, decision: Decision, route: Route, env: Environment
    ) -> None:
        start = time.perf_counter()
        try:
            with COMPUTE:
                result = usecase.run(route, decision.params, env)
            status, error = "finished", ""
        except Exception as exc:  # the run record shows the failure; secrets are redacted
            result, status = {}, "failed"
            error = redact_environment(f"{type(exc).__name__}: {exc}")[:500]
        with self._lock:
            run.result = _finite(result)
            run.status, run.error = status, error
            run.seconds = time.perf_counter() - start
            run.finished = _now()
            self._save(run)

    def get(self, run_id: str) -> EngineRun | None:
        with self._lock:
            return self._runs.get(run_id)

    def recent(self, n: int = 20) -> list[EngineRun]:
        with self._lock:
            return sorted(self._runs.values(), key=lambda r: r.id, reverse=True)[:n]
