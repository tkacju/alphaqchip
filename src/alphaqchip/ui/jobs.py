"""Campaign jobs started from the UI: subprocesses of the CLI with a log and a status.

One job runs at a time (a campaign can take most of a laptop's memory). Jobs are
recorded in ``<results>/ui/jobs.json`` so the list survives a restart of the UI; a
job that was running when the UI stopped is shown as ``lost``.
"""

from __future__ import annotations

import json
import os
import re
import secrets
import signal
import subprocess
import threading
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

RUN_DIRECTORY = re.compile(r"^run directory: (.+)$")
NOISE = ("invalid genome ",)  # proposal rejections: counted, not shown line by line

Spawn = Callable[..., Any]  # subprocess.Popen or a test double


class BusyError(RuntimeError):
    """Another campaign is still running."""


def _now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


@dataclass
class Job:
    id: str
    command: str
    intake: dict[str, Any]
    started: str
    status: str = "running"  # running | finished | failed | cancelled | lost
    returncode: int | None = None
    finished: str | None = None
    run_id: str | None = None
    argv: list[str] = field(default_factory=list)


class JobManager:
    def __init__(self, root: Path, spawn: Spawn = subprocess.Popen) -> None:
        self.root = root
        self.spawn = spawn
        self._jobs: dict[str, Job] = {}
        self._procs: dict[str, Any] = {}
        self._lock = threading.Lock()
        self._load()

    # ------------------------------------------------------------ records
    @property
    def _record(self) -> Path:
        return self.root / "jobs.json"

    def _load(self) -> None:
        if not self._record.is_file():
            return
        try:
            items = json.loads(self._record.read_text())
        except (OSError, json.JSONDecodeError):
            return
        for item in items:
            job = Job(**item)
            if job.status == "running":  # its process belonged to an earlier UI
                job.status = "lost"
            self._jobs[job.id] = job

    def _save(self) -> None:
        self.root.mkdir(parents=True, exist_ok=True)
        tmp = self._record.with_suffix(".tmp")
        tmp.write_text(json.dumps([asdict(j) for j in self._jobs.values()], indent=2))
        tmp.replace(self._record)

    def log_path(self, job_id: str) -> Path:
        return self.root / "jobs" / job_id / "log.txt"

    # ------------------------------------------------------------ lifecycle
    def start(
        self,
        argv: list[str],
        command: str,
        intake: dict[str, Any],
        *,
        cwd: Path,
        env: dict[str, str],
    ) -> Job:
        with self._lock:
            if any(j.status == "running" for j in self._jobs.values()):
                raise BusyError("a campaign is already running; wait for it or cancel it")
            job_id = f"{datetime.now(UTC):%Y%m%dT%H%M%SZ}-{secrets.token_hex(3)}"
            log = self.log_path(job_id)
            log.parent.mkdir(parents=True, exist_ok=True)
            with log.open("wb") as fh:
                proc = self.spawn(
                    argv,
                    cwd=cwd,
                    env=env,
                    stdout=fh,
                    stderr=subprocess.STDOUT,
                    start_new_session=True,  # cancel stops the campaign and its workers
                )
            job = Job(job_id, command, intake, _now(), argv=list(argv))
            self._jobs[job_id] = job
            self._procs[job_id] = proc
            self._save()
        threading.Thread(target=self._wait, args=(job_id,), daemon=True).start()
        return job

    def _wait(self, job_id: str) -> None:
        returncode = self._procs[job_id].wait()
        with self._lock:
            job = self._jobs[job_id]
            if job.status == "running":
                job.status = "finished" if returncode == 0 else "failed"
            job.returncode = returncode
            job.finished = _now()
            job.run_id = self._run_id(job_id)
            self._procs.pop(job_id, None)
            self._save()

    def cancel(self, job_id: str) -> Job:
        with self._lock:
            job = self._jobs.get(job_id)
            if job is None:
                raise KeyError(job_id)
            proc = self._procs.get(job_id)
            if job.status == "running" and proc is not None:
                job.status = "cancelled"
                try:
                    os.killpg(proc.pid, signal.SIGTERM)
                except (ProcessLookupError, PermissionError):
                    proc.terminate()
                self._save()
            return job

    # ------------------------------------------------------------ queries
    def get(self, job_id: str) -> Job | None:
        with self._lock:
            return self._jobs.get(job_id)

    def recent(self) -> list[Job]:
        with self._lock:
            return sorted(self._jobs.values(), key=lambda j: j.id, reverse=True)

    def running(self) -> Job | None:
        with self._lock:
            return next((j for j in self._jobs.values() if j.status == "running"), None)

    def _lines(self, job_id: str) -> list[str]:
        path = self.log_path(job_id)
        if not path.is_file():
            return []
        return path.read_text(errors="replace").splitlines()

    def _run_id(self, job_id: str) -> str | None:
        for line in reversed(self._lines(job_id)):
            match = RUN_DIRECTORY.match(line.strip())
            if match:
                return Path(match.group(1)).name
        return None

    def log_tail(self, job_id: str, n: int = 40) -> dict[str, Any]:
        """The last ``n`` informative lines and how many rejected proposals were logged."""
        lines = self._lines(job_id)
        shown = [line for line in lines if not line.startswith(NOISE)]
        return {"lines": shown[-n:], "rejected_proposals": len(lines) - len(shown)}
