"""TSGP Fabric v0: workloads as kernel graphs, planned, executed, benchmarked and recorded.

Follows the TSGP Hybrid Compute Fabric strategy (v1.0, October 2026):
* Workload IR (section 4.2): a workload has an objective, inputs, targets, security
  constraints, acceptance criteria and a graph of kernels;
* planner v0 (sections 4.3, 13, 14): deterministic; per kernel, classical first, the
  measured fastest available backend, a fallback backend and the classical baseline; a
  quantum candidate kernel is routed to a QPU only after a passed acceptance test, so
  the planner can and does decide "do not use quantum";
* runtime: kernels in order, graceful fallback when a backend fails;
* benchmark harness (section 4.4): ``benchmark`` mode runs every classical backend and
  checks that the results agree (the P0 exit criterion); ``hybrid`` mode runs the
  quantum candidate through the provider interface next to the classical baseline
  (the Appendix A demo);
* provenance (section 4.7) on every kernel; a hash-chained, append-only audit log
  (section 8); hardware requirements recorded as a product output (section 6, P3).
"""

from __future__ import annotations

import hashlib
import json
import math
import platform
import secrets
import sys
import threading
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any, ClassVar, Literal

import numpy as np

from alphaqchip import __version__
from alphaqchip.campaign.planner import Representation, Resource
from alphaqchip.core.redaction import redact_environment
from alphaqchip.engine.core import (
    AVAILABLE,
    COMPUTE,
    Environment,
    Evidence,
    Param,
    RequestError,
    Route,
    decide,
)
from alphaqchip.engine.providers import PROVIDERS, ProviderUnavailableError, Qubo

Mode = Literal["classical", "hybrid", "benchmark"]
MODES: tuple[str, ...] = ("classical", "hybrid", "benchmark")
REPO_ROOT = Path(__file__).resolve().parents[3]


def _now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def _finite(obj: Any) -> Any:
    if isinstance(obj, bool | np.bool_):
        return bool(obj)
    if isinstance(obj, float | np.floating):
        value = float(obj)
        return value if math.isfinite(value) else None
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, dict):
        return {str(k): _finite(v) for k, v in obj.items()}
    if isinstance(obj, list | tuple | set):
        return [_finite(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _finite(obj.tolist())
    return obj


def digest(obj: Any) -> str:
    """SHA-256 of a canonical JSON form (arrays by their bytes)."""
    h = hashlib.sha256()

    def feed(x: Any) -> None:
        if isinstance(x, np.ndarray):
            h.update(str(x.dtype).encode() + str(x.shape).encode())
            h.update(np.ascontiguousarray(x).tobytes())
        elif isinstance(x, dict):
            for k in sorted(x):
                h.update(str(k).encode())
                feed(x[k])
        elif isinstance(x, list | tuple):
            for v in x:
                feed(v)
        else:
            h.update(json.dumps(x, sort_keys=True, default=str).encode())

    feed(obj)
    return h.hexdigest()


# ------------------------------------------------------------------ Workload IR
@dataclass(frozen=True)
class Kernel:
    id: str
    title: str
    representation: Representation
    problem_class: str
    depends_on: tuple[str, ...] = ()
    backends: tuple[str, ...] = ("cpu",)  # implementations: "cpu", "gpu", "qpu"
    quantum_candidate: bool = False
    description: str = ""


@dataclass(frozen=True)
class Criterion:
    name: str
    metric: str
    op: Literal[">=", "<="]
    threshold: float
    unit: str = ""

    def check(self, metrics: dict[str, Any]) -> dict[str, Any]:
        value = metrics.get(self.metric)
        if value is None or (isinstance(value, float) and not math.isfinite(value)):
            passed = None
        else:
            passed = bool(value >= self.threshold if self.op == ">=" else value <= self.threshold)
        return {
            "name": self.name,
            "metric": self.metric,
            "op": self.op,
            "threshold": self.threshold,
            "unit": self.unit,
            "value": value,
            "passed": passed,
        }


class Workload:
    """A workload of a pack: parameters, kernels, acceptance criteria and implementations."""

    id = ""
    pack = ""
    title = ""
    objective = ""
    summary = ""
    params: tuple[Param, ...] = ()
    kernels: tuple[Kernel, ...] = ()
    acceptance: tuple[Criterion, ...] = ()
    targets: ClassVar[dict[str, str]] = {}
    security: ClassVar[dict[str, str]] = {}
    inputs_description: tuple[str, ...] = ()
    synthetic_data = True

    def parse(self, raw: dict[str, Any] | None) -> dict[str, Any]:
        raw = dict(raw or {})
        unknown = sorted(set(raw) - {p.name for p in self.params})
        if unknown:
            raise RequestError(f"unknown parameters: {', '.join(unknown)}")
        return {p.name: p.coerce(raw.get(p.name)) for p in self.params}

    # implementations (overridden by each workload)
    def inputs(self, p: dict[str, Any]) -> dict[str, Any]:
        raise NotImplementedError

    def input_digest(self, state: dict[str, Any]) -> str:
        raise NotImplementedError

    def estimate(
        self, kernel: str, backend: str, p: dict[str, Any], env: Environment
    ) -> float | None:
        return None

    def run_kernel(
        self, kernel: str, backend: str, state: dict[str, Any], p: dict[str, Any], env: Environment
    ) -> tuple[dict[str, Any], dict[str, Any]]:
        """(outputs merged into the state, JSON-safe metrics)."""
        raise NotImplementedError

    def agreement(self, kernel: str, a: dict[str, Any], b: dict[str, Any]) -> dict[str, Any]:
        """How far two backends' outputs of a kernel agree (benchmark mode)."""
        return {}

    def quantum_problem(self, state: dict[str, Any], p: dict[str, Any]) -> Qubo:
        raise NotImplementedError

    def quantum_acceptance(
        self, classical: dict[str, Any], classical_seconds: float, quantum: dict[str, Any]
    ) -> tuple[bool, str]:
        """Compare a quantum result with the classical outputs; timings come from the
        runtime, never from kernel outputs (outputs are digested for reproducibility)."""
        raise NotImplementedError

    def report(self, state: dict[str, Any], p: dict[str, Any]) -> dict[str, Any]:
        raise NotImplementedError

    def requirements(self, state: dict[str, Any], p: dict[str, Any]) -> list[dict[str, Any]]:
        return []

    def spec(self, p: dict[str, Any] | None = None) -> dict[str, Any]:
        return {
            "id": self.id,
            "pack": self.pack,
            "title": self.title,
            "objective": self.objective,
            "summary": self.summary,
            "inputs": list(self.inputs_description),
            "synthetic_data": self.synthetic_data,
            "targets": self.targets,
            "security": self.security,
            "acceptance": [asdict(c) for c in self.acceptance],
            "kernels": [
                {**asdict(k), "representation": k.representation.value} for k in self.kernels
            ],
            "params": [x.spec() for x in self.params],
        }


# ------------------------------------------------------------------ execution plan
@dataclass
class KernelPlan:
    kernel: str
    title: str
    representation: str
    selected: str
    fallback: str | None
    baseline: str
    routes: list[Route]
    rationale: str
    quantum_candidate: bool
    quantum_path: str | None = None  # provider run next to the baseline (hybrid mode)
    compare: list[str] = field(default_factory=list)  # backends benchmarked (benchmark mode)

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["routes"] = [r.to_dict() for r in self.routes]
        return data


@dataclass
class ExecutionPlan:
    workload: str
    mode: str
    params: dict[str, Any]
    kernels: list[KernelPlan]
    evidence_required: list[str]
    created: str = field(default_factory=_now)

    def to_dict(self) -> dict[str, Any]:
        return {
            "workload": self.workload,
            "mode": self.mode,
            "params": self.params,
            "kernels": [k.to_dict() for k in self.kernels],
            "evidence_required": self.evidence_required,
            "created": self.created,
        }


def _routes(workload: Workload, kernel: Kernel, p: dict[str, Any], env: Environment) -> list[Route]:
    routes: list[Route] = []
    if "cpu" in kernel.backends:
        routes.append(
            Route(
                "cpu",
                Resource.CPU,
                kernel.title,
                AVAILABLE,
                workload.estimate(kernel.id, "cpu", p, env),
                None,
                Evidence.MEASURED,
                "measured on this machine" if len(kernel.backends) > 1 else "only backend",
            )
        )
    if "gpu" in kernel.backends:
        if env.gpu:
            routes.append(
                Route(
                    "gpu",
                    Resource.GPU,
                    kernel.title,
                    AVAILABLE,
                    workload.estimate(kernel.id, "gpu", p, env),
                    None,
                    Evidence.MEASURED,
                    f"measured on this machine after a warm-up ({env.gpu_name or env.gpu})",
                )
            )
        else:
            routes.append(
                Route(
                    "gpu",
                    Resource.GPU,
                    kernel.title,
                    "unavailable here",
                    note="no CUDA or Metal GPU found",
                )
            )
    if "qpu" in kernel.backends:
        for provider in PROVIDERS.values():
            cap = provider.get_capabilities()
            resource = Resource.TSGP_QPU if provider.id == "qpu.tsgp" else Resource.EXTERNAL_QPU
            if cap.emulated:
                routes.append(
                    Route(
                        provider.id,
                        Resource.CPU,
                        f"QAOA via {provider.name}",
                        AVAILABLE,
                        workload.estimate(kernel.id, provider.id, p, env),
                        None,
                        Evidence.MODEL,
                        cap.notes,
                        emulates=Resource.TSGP_QPU,
                    )
                )
            else:
                routes.append(
                    Route(
                        provider.id,
                        resource,
                        f"QAOA via {provider.name}",
                        cap.status,
                        note=cap.notes,
                        acceptance="not run: provider unavailable",
                    )
                )
    return routes


def plan(
    workload: Workload, raw: dict[str, Any] | None, env: Environment, mode: str
) -> ExecutionPlan:
    """Planner v0: deterministic, classical first, measured backend choice per kernel."""
    if mode not in MODES:
        raise RequestError(f"mode: choose one of {', '.join(MODES)}")
    p = workload.parse(raw)
    kernels = []
    for kernel in workload.kernels:
        routes = _routes(workload, kernel, p, env)
        chosen, rationale = decide(routes, None, explain_quantum=False)
        if chosen is None:
            raise RequestError(f"{kernel.title}: {rationale}")
        if len(routes) == 1:
            rationale = f"One implementation ({routes[0].resource.value}): nothing to choose."
        quantum = [r for r in routes if r.quantum]
        if quantum and not any(r.eligible for r in quantum):
            rationale += " Do not use quantum: " + "; ".join(
                f"{r.method.removeprefix('QAOA via ')}: "
                + ("classical emulation, demonstration only" if r.emulates else r.status)
                for r in quantum
            )
            rationale += "."
        classical = [r.id for r in routes if r.id in ("cpu", "gpu") and r.status == AVAILABLE]
        fallback = "cpu" if chosen != "cpu" and "cpu" in classical else None
        quantum_path = None
        if mode == "hybrid" and kernel.quantum_candidate:
            quantum_path = "qpu.emulator"
            rationale += (
                " Hybrid run: the quantum candidate also runs through the provider interface "
                "next to the classical baseline; its result is adopted only if it passes the "
                "acceptance test."
            )
        kernels.append(
            KernelPlan(
                kernel.id,
                kernel.title,
                kernel.representation.value,
                chosen,
                fallback,
                "cpu",
                routes,
                rationale,
                kernel.quantum_candidate,
                quantum_path,
                classical if mode == "benchmark" and len(classical) > 1 else [],
            )
        )
    evidence = [
        "input digest (SHA-256)",
        "code and library versions",
        "backend and device per kernel",
        "parameters",
        "per-kernel timing and output digest",
        "acceptance criteria against the workload's targets",
    ]
    return ExecutionPlan(workload.id, mode, p, kernels, evidence)


# ------------------------------------------------------------------ provenance
def _git_commit() -> str:
    head = REPO_ROOT / ".git" / "HEAD"
    try:
        ref = head.read_text().strip()
        if ref.startswith("ref: "):
            return (REPO_ROOT / ".git" / ref[5:]).read_text().strip()[:12]
        return ref[:12]
    except OSError:
        return "unknown"


def provenance(env: Environment) -> dict[str, Any]:
    versions = {"alphaqchip": __version__, "numpy": np.__version__}
    try:
        import torch

        versions["torch"] = torch.__version__
    except ImportError:
        pass
    return {
        "code": {"commit": _git_commit(), **versions, "python": sys.version.split()[0]},
        "machine": {
            "platform": platform.platform(),
            "cpu cores": env.cpu_cores,
            "gpu": env.gpu_name or "none",
        },
        "network": "no outbound calls: every kernel and provider used here is local",
    }


# ------------------------------------------------------------------ audit log
class AuditLog:
    """Append-only JSON lines; each entry carries the hash of the previous one, so a
    changed, removed or reordered entry breaks the chain (tamper evidence)."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self._lock = threading.Lock()

    @staticmethod
    def _hash(entry: dict[str, Any]) -> str:
        body = {k: v for k, v in entry.items() if k != "hash"}
        return hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest()

    def _last(self) -> tuple[int, str]:
        if not self.path.is_file():
            return 0, "0" * 64
        last = None
        with self.path.open() as fh:
            for line in fh:
                if line.strip():
                    last = line
        if last is None:
            return 0, "0" * 64
        entry = json.loads(last)
        return int(entry["seq"]), str(entry["hash"])

    def append(self, event: str, **data: Any) -> dict[str, Any]:
        with self._lock:
            seq, prev = self._last()
            entry = {"seq": seq + 1, "ts": _now(), "event": event, **_finite(data), "prev": prev}
            entry["hash"] = self._hash(entry)
            self.path.parent.mkdir(parents=True, exist_ok=True)
            with self.path.open("a") as fh:
                fh.write(json.dumps(entry, sort_keys=True) + "\n")
            return entry

    def verify(self) -> dict[str, Any]:
        if not self.path.is_file():
            return {"ok": True, "entries": 0, "first_bad": None}
        prev, count = "0" * 64, 0
        with self.path.open() as fh:
            for line in fh:
                if not line.strip():
                    continue
                count += 1
                try:
                    entry = json.loads(line)
                except json.JSONDecodeError:
                    return {"ok": False, "entries": count, "first_bad": count}
                if entry.get("prev") != prev or entry.get("hash") != self._hash(entry):
                    return {"ok": False, "entries": count, "first_bad": entry.get("seq", count)}
                prev = entry["hash"]
        return {"ok": True, "entries": count, "first_bad": None}


# ------------------------------------------------------------------ requirements registry
class Requirements:
    """Hardware requirements derived from workloads, queryable by the hardware team."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self._lock = threading.Lock()

    def add(self, rows: list[dict[str, Any]]) -> None:
        if not rows:
            return
        with self._lock:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            with self.path.open("a") as fh:
                for row in rows:
                    fh.write(json.dumps(_finite(row), sort_keys=True) + "\n")

    def all(self) -> list[dict[str, Any]]:
        if not self.path.is_file():
            return []
        rows = []
        for line in self.path.read_text().splitlines():
            if line.strip():
                try:
                    rows.append(json.loads(line))
                except json.JSONDecodeError:
                    continue
        return rows


# ------------------------------------------------------------------ runtime
Progress = Callable[[str], None]


def execute(
    workload: Workload,
    execution_plan: ExecutionPlan,
    env: Environment,
    *,
    audit: AuditLog | None = None,
    requirements: Requirements | None = None,
    run_id: str = "",
    progress: Progress = lambda _m: None,
) -> dict[str, Any]:
    """Run a plan: kernels in order, fallback on failure, comparisons by mode."""
    p = execution_plan.params
    started = time.perf_counter()
    state = workload.inputs(p)
    input_digest = workload.input_digest(state)
    generation = time.perf_counter() - started
    if audit:
        audit.append(
            "run started",
            run=run_id,
            workload=workload.id,
            mode=execution_plan.mode,
            input_digest=input_digest,
        )
    records = []
    for kp in execution_plan.kernels:
        progress(f"{kp.kernel}: {kp.selected}")
        before = dict(state)
        record: dict[str, Any] = {
            "kernel": kp.kernel,
            "title": kp.title,
            "planned": kp.selected,
            "estimate": next((r.seconds for r in kp.routes if r.id == kp.selected), None),
        }
        backend = kp.selected
        start = time.perf_counter()
        try:
            with COMPUTE:
                outputs, metrics = workload.run_kernel(kp.kernel, backend, before, p, env)
        except Exception as exc:  # graceful fallback (strategy section 13)
            if kp.fallback is None:
                raise
            record["fallback reason"] = redact_environment(f"{type(exc).__name__}: {exc}")[:300]
            backend = kp.fallback
            start = time.perf_counter()
            with COMPUTE:
                outputs, metrics = workload.run_kernel(kp.kernel, backend, before, p, env)
        record.update(
            backend=backend,
            seconds=time.perf_counter() - start,
            metrics=metrics,
            output_digest=digest({k: outputs[k] for k in sorted(outputs)}),
        )
        state.update(outputs)
        if kp.compare:
            others = {}
            for other in kp.compare:
                if other == backend:
                    continue
                with COMPUTE:
                    # a fair comparison: GPUs compile kernels per shape on first use, so the
                    # other backend runs once untimed, then timed
                    workload.run_kernel(kp.kernel, other, before, p, env)
                    t0 = time.perf_counter()
                    alt, _ = workload.run_kernel(kp.kernel, other, before, p, env)
                    seconds = time.perf_counter() - t0
                others[other] = {
                    "seconds": seconds,
                    "timing": "after an untimed warm-up",
                    **workload.agreement(kp.kernel, outputs, alt),
                }
            record["benchmark"] = others
        if kp.quantum_path:
            with COMPUTE:
                record["quantum"] = _quantum_path(
                    workload, kp, state, p, outputs, record["seconds"]
                )
        records.append(record)
        if audit:
            audit.append(
                "kernel finished",
                run=run_id,
                kernel=kp.kernel,
                backend=backend,
                output_digest=record["output_digest"],
            )
    report = workload.report(state, p)
    metrics = {**report.get("metrics", {}), "end-to-end seconds": time.perf_counter() - started}
    acceptance = [c.check(metrics) for c in workload.acceptance]
    rows = [
        {"run": run_id, "workload": workload.id, "recorded": _now(), **row}
        for row in workload.requirements(state, p)
    ]
    if requirements:
        requirements.add(rows)
    passed = [a["passed"] for a in acceptance]
    verdict = "accepted" if all(x is True for x in passed) else "not accepted"
    if audit:
        audit.append(
            "run finished", run=run_id, verdict=verdict, report_digest=digest(_finite(report))
        )
    return _finite(
        {
            "kernels": records,
            "report": report,
            "metrics": metrics,
            "acceptance": acceptance,
            "verdict": verdict,
            "requirements": rows,
            "input digest": input_digest,
            "input generation seconds": generation,
            "provenance": provenance(env),
        }
    )


def _quantum_path(
    workload: Workload,
    kp: KernelPlan,
    state: dict[str, Any],
    p: dict[str, Any],
    classical: dict[str, Any],
    classical_seconds: float,
) -> dict[str, Any]:
    provider = PROVIDERS[kp.quantum_path or "qpu.emulator"]
    problem = workload.quantum_problem(state, p)
    depth = int(p.get("qaoa_depth", 2))
    out: dict[str, Any] = {"provider": provider.name, "emulated": True}
    try:
        out["resources"] = provider.estimate_resources(problem, depth)
        start = time.perf_counter()
        job = provider.submit_problem(problem, depth)
        result = provider.get_result(job)
        out["seconds"] = time.perf_counter() - start
    except ProviderUnavailableError as exc:
        out.update(status="not run", reason=str(exc))
        return out
    passed, why = workload.quantum_acceptance(classical, classical_seconds, result)
    out.update(
        status="ran (classical emulation, not a QPU)",
        result={k: v for k, v in result.items() if k != "assignment"},
        acceptance="passed: " + why if passed else "not passed: " + why,
        adopted="quantum result" if passed else "classical baseline (graceful fallback)",
    )
    return out


# ------------------------------------------------------------------ runs
@dataclass
class FabricRun:
    id: str
    workload: str
    title: str
    mode: str
    started: str
    plan: dict[str, Any]
    status: str = "running"
    finished: str | None = None
    seconds: float | None = None
    progress: str = ""
    result: dict[str, Any] = field(default_factory=dict)
    error: str = ""


class FabricRuns:
    """Workload runs in a background thread, one at a time, recorded as JSON."""

    def __init__(self, root: Path) -> None:
        self.root = root
        self.runs_dir = root / "runs"
        self.audit = AuditLog(root / "audit.jsonl")
        self.requirements = Requirements(root / "requirements.jsonl")
        self._runs: dict[str, FabricRun] = {}
        self._lock = threading.Lock()
        self._load()

    def _load(self) -> None:
        if not self.runs_dir.is_dir():
            return
        for path in sorted(self.runs_dir.glob("*.json"))[-30:]:
            try:
                run = FabricRun(**json.loads(path.read_text()))
            except (OSError, json.JSONDecodeError, TypeError):
                continue
            if run.status == "running":
                run.status, run.error = "failed", "the UI stopped during the run"
            self._runs[run.id] = run

    def _save(self, run: FabricRun) -> None:
        self.runs_dir.mkdir(parents=True, exist_ok=True)
        path = self.runs_dir / f"{run.id}.json"
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(_finite(asdict(run)), indent=2, allow_nan=False))
        tmp.replace(path)

    def start(
        self, workload: Workload, execution_plan: ExecutionPlan, env: Environment
    ) -> FabricRun:
        with self._lock:
            if any(r.status == "running" for r in self._runs.values()):
                raise RuntimeError("a workload run is still executing; wait for it to finish")
            run_id = f"{datetime.now(UTC):%Y%m%dT%H%M%SZ}-{secrets.token_hex(3)}"
            run = FabricRun(
                run_id,
                workload.id,
                workload.title,
                execution_plan.mode,
                _now(),
                _finite(execution_plan.to_dict()),
            )
            self._runs[run_id] = run
            self._save(run)
        self.audit.append(
            "plan approved",
            run=run_id,
            workload=workload.id,
            mode=execution_plan.mode,
            plan_digest=digest(run.plan),
        )
        threading.Thread(
            target=self._execute, args=(run, workload, execution_plan, env), daemon=True
        ).start()
        return run

    def _execute(
        self, run: FabricRun, workload: Workload, execution_plan: ExecutionPlan, env: Environment
    ) -> None:
        start = time.perf_counter()

        def progress(message: str) -> None:
            run.progress = message

        try:
            result = execute(
                workload,
                execution_plan,
                env,
                audit=self.audit,
                requirements=self.requirements,
                run_id=run.id,
                progress=progress,
            )
            status, error = "finished", ""
        except Exception as exc:  # the record shows the failure; secrets are redacted
            result, status = {}, "failed"
            error = redact_environment(f"{type(exc).__name__}: {exc}")[:500]
            self.audit.append("run failed", run=run.id, error=error)
        with self._lock:
            run.result, run.status, run.error = result, status, error
            run.seconds = time.perf_counter() - start
            run.finished = _now()
            self._save(run)

    def get(self, run_id: str) -> FabricRun | None:
        with self._lock:
            return self._runs.get(run_id)

    def recent(self, n: int = 20) -> list[FabricRun]:
        with self._lock:
            return sorted(self._runs.values(), key=lambda r: r.id, reverse=True)[:n]


# ------------------------------------------------------------------ deployment posture
def posture(runs: FabricRuns) -> list[dict[str, str]]:
    """Strategy section 8, checked against the running system: met, partial or not yet."""
    chain = runs.audit.verify()
    return [
        {
            "requirement": "On-prem / local execution; cloud optional",
            "status": "met",
            "evidence": "UI and every kernel run on this machine (127.0.0.1)",
        },
        {
            "requirement": "No mandatory external telemetry; outbound access auditable",
            "status": "met",
            "evidence": "no outbound calls (tested with sockets blocked)",
        },
        {
            "requirement": "Offline / local models for AI components",
            "status": "met",
            "evidence": "models are trained locally per run; nothing is downloaded",
        },
        {
            "requirement": "Data lineage and result provenance through every stage",
            "status": "met",
            "evidence": "input digest, per-kernel output digests, versions, device",
        },
        {
            "requirement": "Immutable audit logs",
            "status": "partial" if chain["ok"] else "broken",
            "evidence": f"hash-chained log, {chain['entries']} entries, "
            + ("chain verified" if chain["ok"] else f"chain broken at entry {chain['first_bad']}")
            + "; tamper-evident, not immutable: unsigned and not anchored outside this "
            "machine, so a writer with file access could rebuild the chain",
        },
        {
            "requirement": "Fine-grained authorization (RBAC/ABAC), tenant separation",
            "status": "not yet",
            "evidence": "single local user with a session token",
        },
        {
            "requirement": "Crypto-agile transport and storage interfaces",
            "status": "not yet",
            "evidence": "loopback HTTP only; storage unencrypted",
        },
        {
            "requirement": "Reproducible builds, signed artifacts, SBOM, pinned dependencies",
            "status": "partial",
            "evidence": "versions recorded per run; no signing or SBOM yet",
        },
        {
            "requirement": "Separate data, orchestration and hardware-control planes",
            "status": "partial",
            "evidence": "no hardware-control plane exists yet (TSGP QPU: P4)",
        },
    ]
