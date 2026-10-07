"""Routes, the decision rule and the use-case interface of the decision engine.

Rules (docs/engine.md):
* a route runs only when its status is ``available``;
* a route on a QPU is eligible only after it passes an acceptance test against the
  classical baseline on a matched budget; none has, so none is chosen today;
* an emulated QPU route is a classical simulation: never chosen automatically, run only
  as a labelled demonstration, and refused where it would mislead (randomness);
* among eligible routes that meet the quality target, the fastest estimate wins
  (ties go to the simpler resource).
"""

from __future__ import annotations

import math
import threading
import time
from collections.abc import Callable
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from enum import StrEnum
from typing import Any, Literal

from alphaqchip.campaign.planner import Representation, Resource

AVAILABLE = "available"
QPU_RESOURCES = (Resource.EXTERNAL_QPU, Resource.TSGP_QPU)
RESOURCE_ORDER = {r: i for i, r in enumerate(Resource)}


class Evidence(StrEnum):
    MEASURED = "measured here"
    LITERATURE = "literature"
    MODEL = "stated model"


class RequestError(ValueError):
    """A request the use case cannot accept (unknown or out-of-range parameter, route)."""


@dataclass(frozen=True)
class Param:
    name: str
    label: str
    kind: Literal["int", "float", "choice", "bool"]
    default: Any
    minimum: float | None = None
    maximum: float | None = None
    choices: tuple[str, ...] = ()
    help: str = ""
    unit: str = ""

    def coerce(self, value: Any) -> Any:
        if value is None:
            return self.default
        try:
            if self.kind == "bool":
                if isinstance(value, bool):
                    return value
                raise TypeError
            if self.kind == "choice":
                if value not in self.choices:
                    raise RequestError(f"{self.label}: choose one of {', '.join(self.choices)}")
                return value
            number = int(value) if self.kind == "int" else float(value)
            if self.kind == "int" and float(value) != number:
                raise TypeError
        except (TypeError, ValueError) as exc:
            if isinstance(exc, RequestError):
                raise
            raise RequestError(f"{self.label}: expected {self.kind}") from exc
        if not math.isfinite(number):
            raise RequestError(f"{self.label}: must be finite")
        if self.minimum is not None and number < self.minimum:
            raise RequestError(f"{self.label}: at least {self.minimum:g}")
        if self.maximum is not None and number > self.maximum:
            raise RequestError(f"{self.label}: at most {self.maximum:g}")
        return number

    def spec(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class Route:
    id: str
    resource: Resource
    method: str
    status: str  # available | unavailable here | no backend | infeasible | needs HPC | refused
    seconds: float | None = None
    quality: float | None = None
    evidence: Evidence = Evidence.MODEL
    note: str = ""
    citation: str = ""
    emulates: Resource | None = None  # a classical run of a route that targets a QPU
    acceptance: str = ""  # QPU routes: "passed: ..." or why not
    blocked: str = ""  # the request forbids this route (e.g. "requires quantum entropy")
    eligible: bool = False
    reason: str = ""

    @property
    def quantum(self) -> bool:
        return self.resource in QPU_RESOURCES or self.emulates is not None

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["resource"] = self.resource.value
        data["emulates"] = self.emulates.value if self.emulates else None
        data["evidence"] = self.evidence.value
        data["quantum"] = self.quantum
        return data


def _fmt_seconds(seconds: float | None) -> str:
    if seconds is None or not math.isfinite(seconds):
        return "no estimate"
    if seconds < 1e-3:
        return "< 1 ms"
    if seconds < 1:
        return f"{seconds * 1e3:.0f} ms"
    if seconds < 120:
        return f"{seconds:.1f} s"
    return f"{seconds / 60:.0f} min"


def decide(
    routes: list[Route],
    quality_target: float | None,
    higher_is_better: bool = True,
    explain_quantum: bool = True,
) -> tuple[str | None, str]:
    """Mark each route eligible or not (with the reason) and choose one. The rationale
    lists the quantum routes and why each was ruled out unless ``explain_quantum`` is
    false (callers that explain them their own way)."""
    for r in routes:
        r.eligible = False
        if r.status != AVAILABLE:
            r.reason = r.note or r.status
        elif r.blocked:
            r.reason = r.blocked
        elif r.emulates is not None:
            r.reason = "classical emulation of a QPU route: demonstration only"
        elif r.resource in QPU_RESOURCES and not r.acceptance.startswith("passed"):
            r.reason = "no passed acceptance test against the classical baseline"
        elif (
            quality_target is not None
            and r.quality is not None
            and (r.quality < quality_target if higher_is_better else r.quality > quality_target)
        ):
            r.reason = f"expected quality {r.quality:.3g} misses the target {quality_target:.3g}"
        else:
            r.eligible = True
            r.reason = "meets the request"
    eligible = [r for r in routes if r.eligible]
    if not eligible:
        return None, "No route can serve this request: " + "; ".join(
            f"{r.method} ({r.resource.value}): {r.reason}" for r in routes
        )
    best = min(
        eligible,
        key=lambda r: (
            r.seconds if r.seconds is not None and math.isfinite(r.seconds) else math.inf,
            RESOURCE_ORDER[r.resource],
        ),
    )
    others = [r for r in eligible if r is not best]
    text = (
        f"{best.method} on {best.resource.value}: the fastest eligible estimate "
        f"({_fmt_seconds(best.seconds)}, {best.evidence.value})."
    )
    if others:
        text += " Also eligible: " + "; ".join(
            f"{r.method} on {r.resource.value} ({_fmt_seconds(r.seconds)})" for r in others
        )
        text += "."
    quantum = [r for r in routes if r.quantum]
    if quantum and explain_quantum:
        text += " Quantum routes: " + "; ".join(
            f"{r.method} ({'emulated' if r.emulates else r.resource.value}): {r.reason}"
            for r in quantum
        )
        text += "."
    return best.id, text


# ------------------------------------------------------------------ environment
@dataclass(frozen=True)
class Environment:
    cpu_cores: int
    memory_bytes: int
    gpu: str | None  # "cuda" | "mps" | None
    gpu_name: str
    hpc: bool
    qpu_backends: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def probe() -> Environment:
    """What this machine offers (GPU through PyTorch, if installed)."""
    import os
    import shutil

    cores = os.cpu_count() or 1
    try:
        memory = int(os.sysconf("SC_PAGE_SIZE")) * int(os.sysconf("SC_PHYS_PAGES"))
    except (ValueError, OSError, AttributeError):
        memory = 0
    gpu, name = None, ""
    try:
        import torch

        if torch.cuda.is_available():
            gpu, name = "cuda", torch.cuda.get_device_name(0)
        elif torch.backends.mps.is_available():
            gpu, name = "mps", "Apple GPU (Metal)"
    except ImportError:
        pass
    hpc = shutil.which("sbatch") is not None
    return Environment(cores, memory, gpu, name, hpc)


_CALIBRATION: dict[str, tuple[float, str]] = {}


# One compute job at a time: GPU backends (Metal in particular) are not thread-safe, and
# concurrent micro-benchmarks would skew each other. Measurements and kernel runs hold it.
COMPUTE = threading.RLock()


def measured(
    key: str,
    fn: Callable[[], Any],
    repeats: int = 3,
    warmup: Callable[[], Any] | None = None,
) -> float:
    """Best-of-``repeats`` wall time of ``fn`` in seconds, cached per process. ``warmup``
    runs once, untimed, before the first measurement (GPU kernels compile per shape);
    a cached value is returned without touching any device."""
    cached = _CALIBRATION.get(key)
    if cached is not None:
        return cached[0]
    with COMPUTE:
        if key not in _CALIBRATION:
            if warmup is not None:
                warmup()
            best = math.inf
            for _ in range(repeats):
                start = time.perf_counter()
                fn()
                best = min(best, time.perf_counter() - start)
            _CALIBRATION[key] = (best, datetime.now(UTC).strftime("%H:%M:%S UTC"))
        return _CALIBRATION[key][0]


def calibrations() -> dict[str, dict[str, Any]]:
    return {k: {"seconds": s, "at": at} for k, (s, at) in _CALIBRATION.items()}


# ------------------------------------------------------------------ use cases
class UseCase:
    """A request type: parameters, problem extraction, routes, and how to run each route."""

    id = ""
    domain = ""  # processor | security | compute
    title = ""
    summary = ""
    representation = Representation.SIMULATION
    quality_label = ""
    higher_is_better = True
    params: tuple[Param, ...] = ()
    synthetic_data = False  # inputs are generated for the demonstration

    def parse(self, raw: dict[str, Any] | None) -> dict[str, Any]:
        raw = dict(raw or {})
        known = {p.name for p in self.params}
        unknown = sorted(set(raw) - known)
        if unknown:
            raise RequestError(f"unknown parameters: {', '.join(unknown)}")
        return {p.name: p.coerce(raw.get(p.name)) for p in self.params}

    def profile(self, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        return {}

    def quality_target(self, p: dict[str, Any]) -> float | None:
        return None

    def routes(self, p: dict[str, Any], env: Environment) -> list[Route]:
        raise NotImplementedError

    def run(self, route: Route, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        raise NotImplementedError

    def spec(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "domain": self.domain,
            "title": self.title,
            "summary": self.summary,
            "representation": self.representation.value,
            "quality_label": self.quality_label,
            "higher_is_better": self.higher_is_better,
            "synthetic_data": self.synthetic_data,
            "params": [p.spec() for p in self.params],
        }


@dataclass
class Decision:
    usecase: str
    params: dict[str, Any]
    representation: str
    profile: dict[str, Any]
    quality_label: str
    quality_target: float | None
    routes: list[Route]
    chosen: str | None
    rationale: str
    created: str = field(default_factory=lambda: datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"))

    def route(self, route_id: str) -> Route:
        for r in self.routes:
            if r.id == route_id:
                return r
        raise RequestError(f"no route {route_id!r}")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["routes"] = [r.to_dict() for r in self.routes]
        return data


def make_decision(usecase: UseCase, raw: dict[str, Any] | None, env: Environment) -> Decision:
    p = usecase.parse(raw)
    routes = usecase.routes(p, env)
    target = usecase.quality_target(p)
    chosen, rationale = decide(routes, target, usecase.higher_is_better)
    return Decision(
        usecase.id,
        p,
        usecase.representation.value,
        usecase.profile(p, env),
        usecase.quality_label,
        target,
        routes,
        chosen,
        rationale,
    )


def runnable(decision: Decision, route_id: str | None) -> Route:
    """The route a run may execute: the chosen one, another eligible one, or an emulated
    QPU route as a demonstration. Unavailable, blocked and refused routes never run."""
    if route_id is None:
        if decision.chosen is None:
            raise RequestError(decision.rationale)
        return decision.route(decision.chosen)
    route = decision.route(route_id)
    if route.status != AVAILABLE:
        raise RequestError(f"{route.method}: {route.reason or route.status}")
    if route.blocked:
        raise RequestError(f"{route.method}: {route.blocked}")
    if not route.eligible and route.emulates is None:
        raise RequestError(f"{route.method}: {route.reason}")
    return route
