"""Strict (placeholder-free) evaluation of one design: bound, requirement, data coverage.

The design is evaluated with the physics stages of the pipeline and the
circuit-level surface code (Stim + PyMatching), at the stated values of its
inputs (no sampling), after every unknown has been replaced by an explicit
stand-in (:mod:`alphaqchip.strict.inputs`):

1. **Bound.** Every unknown at its optimistic limit. A threshold scale below 1
   means the known data alone rule the design out.
2. **Requirement.** The common error every unknown error must reach for the
   threshold scale to be 1. It is found by a secant search on 1/scale, which is
   nearly linear in the unknown errors.
3. **Data coverage.** The share of the dossier's critical aspects that are
   sourced, computed or set by design (:mod:`alphaqchip.dossier`); stand-ins count
   as missing.

Every reported number is audited: the threshold scale must carry no toy taint,
and every input it was computed from must be measured, transferred, computed,
designed or an explicit stand-in. A design that would need a TOY rule or an
unbounded unknown is refused with the reason, never evaluated with a guess.

Model assumptions (not values; they hold for every design alike) are listed in
:data:`MODEL_ASSUMPTIONS`.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from alphaqchip.core.models import Candidate
from alphaqchip.dossier import assess, score, toy_origins
from alphaqchip.evaluation.circuit_qec_stage import CircuitSurfaceCodeStage
from alphaqchip.evaluation.context import DECLARATIONS_KEY
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.evaluation.pipeline import Pipeline
from alphaqchip.evaluation.settings import CircuitQECSettings, ToyPhysicsSettings
from alphaqchip.evaluation.toy_stages import (
    MODEL_ASSUMPTION,
    NEIGHBOUR_FLIPS,
    ToyCellNoiseStage,
    ToyCouplingStage,
    ToyGateStage,
    ToyPrefilterStage,
    ToySpinPhysicsStage,
)
from alphaqchip.strict.inputs import (
    ControlPolicy,
    InputStatus,
    Prepared,
    Scenario,
    Slot,
    SlotKind,
    input_status,
    prepare,
    substitute,
)

if TYPE_CHECKING:
    from alphaqchip.strict.device_screens import DeviceScreenReport

THRESHOLD_KEY = "qec.circuit.threshold_scale"
STRICT_STAGES = (
    "toy.prefilter",
    "toy.spin_physics",
    "toy.couplings",
    "toy.gates",
    "toy.cell_noise",
    "circuit.surface_code",
)
MODEL_ASSUMPTIONS = (
    MODEL_ASSUMPTION,
    "gate error = 1 - prod(1 - p) of the control error and the coherence-limited error "
    "during the gate (T1, T2 of every target); pi pulse and CZ durations from drive and "
    "coupling strengths",
    "idle error per round from T1 and T2 (Pauli-twirled amplitude and phase damping)",
    "dephasing by flips of a coupled electron (telegraph model): nuclei by their hyperfine "
    "electron, electrons by a partner spin coupled inside the cell",
    "point-dipole couplings between spins",
    NEIGHBOUR_FLIPS,
    "rotated surface-code memory in the X and Z bases (the lower threshold counts), Stim "
    "circuit noise (one depolarising channel after every Clifford, flips before measurement "
    "and after reset, idle noise on data with its Pauli split from T1, T2 and spin flips), "
    "PyMatching decoder; leakage counted as depolarising noise",
)


def strict_physics(
    base: ToyPhysicsSettings | None = None, circuit: CircuitQECSettings | None = None
) -> ToyPhysicsSettings:
    """Physics settings for strict runs: strict composition, physics stages only."""
    base = base or ToyPhysicsSettings()
    update: dict[str, Any] = {
        "strict": True,
        "stages": STRICT_STAGES,
        "early_stop": False,
        "electron_telegraph_dephasing": True,
        "neighbour_flip_dephasing": True,
    }
    circuit = circuit or base.circuit_qec
    # a qubit must keep X and Z information: the lower of the two memory thresholds counts
    update["circuit_qec"] = circuit.model_copy(update={"bases": ("z", "x")})
    return base.model_copy(update=update)


@dataclass(frozen=True)
class StrictSettings:
    physics: ToyPhysicsSettings = field(default_factory=strict_physics)
    control: ControlPolicy = "demonstrated"
    requirement_tolerance: float = 0.05  # |1/scale - 1| accepted at the requirement
    max_requirement_steps: int = 6
    probe_error: float = 0.01  # first requirement probe
    max_error: float = 0.75  # above this the unknowns do not limit the design


def build_strict_pipeline(physics: ToyPhysicsSettings) -> Pipeline:
    if not physics.strict:
        raise ValueError("strict evaluation needs ToyPhysicsSettings(strict=True)")
    stages = [
        ToyPrefilterStage(),
        ToySpinPhysicsStage(physics),
        ToyCouplingStage(),
        ToyGateStage(physics),
        ToyCellNoiseStage(physics),
        CircuitSurfaceCodeStage(physics),
    ]
    return Pipeline(stages, name="strict-circuit")


@dataclass(frozen=True)
class Point:
    """One strict pipeline run."""

    scenario: str
    error: float  # requirement value of the unknown errors (0 for the bound)
    threshold_scale: float | None
    channels: dict[str, float]
    t_round_s: float | None
    logical_error_d: dict[int, float]


@dataclass(frozen=True)
class StrictResult:
    name: str
    candidate_id: str
    control: str
    slots: tuple[Slot, ...] = ()
    transferred: tuple[str, ...] = ()
    removed: tuple[str, ...] = ()
    refusals: tuple[str, ...] = ()
    violations: tuple[str, ...] = ()
    bound: float | None = None  # threshold scale with every unknown at its optimistic limit
    requirement: float | None = None  # common error every unknown must reach (inf: not limiting)
    requirement_scale: float | None = None  # threshold scale reached at `requirement`
    t_round_s: float | None = None
    channels: dict[str, float] = field(default_factory=dict)
    coverage: tuple[int, int] = (0, 0)  # (good, critical) dossier aspects
    leaves: dict[str, str] = field(default_factory=dict)  # input path -> status
    flags: tuple[str, ...] = ()
    points: tuple[Point, ...] = ()
    #: device-level screens (:mod:`alphaqchip.strict.device_screens`), when they were run
    device: DeviceScreenReport | None = None

    @property
    def evaluable(self) -> bool:
        return not self.refusals and not self.violations and self.bound is not None

    @property
    def coverage_fraction(self) -> float:
        good, critical = self.coverage
        return good / critical if critical else float("nan")

    @property
    def error_slots(self) -> tuple[Slot, ...]:
        return tuple(s for s in self.slots if s.kind is SlotKind.ERROR)

    @property
    def verdict(self) -> str:
        if self.refusals:
            return "not evaluable: " + self.refusals[0]
        if self.violations:
            return "not evaluable: " + self.violations[0]
        if self.bound is None:
            return "not evaluable: threshold not found"
        if self.bound < 1.0:
            return "ruled out by known data (below threshold even with every unknown perfect)"
        if not self.error_slots:
            return "reaches threshold on known data"
        if self.requirement is None:
            return "requirement not found"
        if math.isinf(self.requirement):
            return "reaches threshold; the unknown errors do not limit it"
        return f"reaches threshold if every unknown error is <= {self.requirement:.2g}"

    @property
    def candidate_status(self) -> str:
        """Threshold candidate only if the bound reaches threshold and the device screens pass:
        'candidate', 'conditional' (screens pass only if unmeasured quantities reach their
        requirements), 'fails device screens', 'below threshold', 'not evaluable' or
        'not screened'."""
        if not self.evaluable:
            return "not evaluable"
        assert self.bound is not None
        if self.bound < 1.0:
            return "below threshold"
        if self.device is None:
            return "not screened"
        if not self.device.passed:
            return "fails device screens"
        return "conditional" if self.device.requirements else "candidate"

    @property
    def full_verdict(self) -> str:
        """The strict verdict and, when screened, the device verdict."""
        if self.device is None:
            return self.verdict
        return f"{self.verdict}; {self.device.verdict}"

    def to_dict(self) -> dict[str, Any]:
        def num(x: float | None) -> float | str | None:
            if x is None:
                return None
            return x if math.isfinite(x) else ("inf" if x > 0 else "-inf")

        return {
            "name": self.name,
            "candidate_id": self.candidate_id,
            "control": self.control,
            "verdict": self.verdict,
            "candidate_status": self.candidate_status,
            "device": None if self.device is None else self.device.to_dict(),
            "bound": num(self.bound),
            "requirement": num(self.requirement),
            "requirement_scale": num(self.requirement_scale),
            "t_round_s": num(self.t_round_s),
            "channels": self.channels,
            "coverage": {"good": self.coverage[0], "critical": self.coverage[1]},
            "slots": [
                {"path": s.path, "kind": s.kind.value, "reason": s.reason, "fields": list(s.fields)}
                for s in self.slots
            ],
            "transferred": list(self.transferred),
            "removed": list(self.removed),
            "refusals": list(self.refusals),
            "violations": list(self.violations),
            "leaves": self.leaves,
            "flags": list(self.flags),
            "points": [
                {
                    "scenario": p.scenario,
                    "error": p.error,
                    "threshold_scale": num(p.threshold_scale),
                    "t_round_s": num(p.t_round_s),
                    "channels": p.channels,
                    "logical_error_per_round": {str(d): v for d, v in p.logical_error_d.items()},
                }
                for p in self.points
            ],
        }


# ------------------------------------------------------------------ audit
def _leaves(evaluation: CandidateEvaluation, candidate: Candidate, key: str) -> dict[str, str]:
    """Status of every input the output ``key`` was computed from."""
    inputs = dict(candidate.iter_estimates())
    found: dict[str, str] = {}
    seen: set[str] = set()
    stack = [key]
    while stack:
        k = stack.pop()
        if k in seen:
            continue
        seen.add(k)
        est = evaluation.outputs.get(k)
        if est is not None:
            stack.extend(est.provenance.derived_from)
        elif k in inputs:
            found[k] = input_status(inputs[k].provenance).value
        elif k == DECLARATIONS_KEY:
            found[k] = InputStatus.DESIGN.value  # structure of the design (no toy data left)
        else:
            found[k] = "not found"
    return dict(sorted(found.items()))


def audit(
    evaluation: CandidateEvaluation, candidate: Candidate
) -> tuple[dict[str, str], list[str]]:
    """Leaves of the threshold scale and every violation of the strict rules."""
    violations = [
        f"{path}: unknown value left in the evaluated design"
        for path, est in candidate.iter_estimates()
        if input_status(est.provenance) is InputStatus.UNKNOWN
    ]
    est = evaluation.outputs.get(THRESHOLD_KEY)
    if est is None:
        return {}, [*violations, "no circuit-level threshold scale (Stim/PyMatching missing?)"]
    if est.contains_toy:
        origins = toy_origins(THRESHOLD_KEY, evaluation, dict(candidate.iter_estimates()))
        violations.append("threshold scale rests on toy data or a TOY rule: " + ", ".join(origins))
    leaves = _leaves(evaluation, candidate, THRESHOLD_KEY)
    bad = [k for k, s in leaves.items() if s in (InputStatus.UNKNOWN.value, "not found")]
    violations += [f"{k}: {leaves[k]} input reaches the threshold scale" for k in bad]
    return leaves, violations


# ----------------------------------------------------------------- running
def _point(scenario: str, error: float, evaluation: CandidateEvaluation) -> Point:
    est = evaluation.outputs.get(THRESHOLD_KEY)
    scale = None if est is None else float(est.value)
    channels: dict[str, float] = {}
    for result in evaluation.results:
        info = result.diagnostics.get("circuit_qec")
        if info:
            channels = {k: float(v) for k, v in info.get("channels", {}).items()}
    t_round = evaluation.outputs.get("noise.t_round")
    logical = {
        int(k.rsplit("_d", 1)[1]): float(v.value)
        for k, v in evaluation.outputs.items()
        if k.startswith("qec.circuit.logical_error_d")
    }
    return Point(
        scenario=scenario,
        error=error,
        threshold_scale=scale,
        channels=channels,
        t_round_s=None if t_round is None else float(t_round.value),
        logical_error_d=logical,
    )


Runner = Callable[[Scenario, float], tuple[Point, CandidateEvaluation, Candidate]]


def _runner(
    prepared: Prepared,
    pipeline: Pipeline,
    only: frozenset[str] | None = None,
    duration_slot: str | None = None,
) -> Runner:
    """Runs at a requirement value: the common error of the unknown errors (``only``: of
    these slots), or, with ``duration_slot``, that slot's duration in seconds."""

    def run(scenario: Scenario, value: float) -> tuple[Point, CandidateEvaluation, Candidate]:
        if duration_slot is not None:
            cand = substitute(
                prepared, scenario, 0.0, only=frozenset(), durations={duration_slot: value}
            )
            error = value
        else:
            cand = substitute(prepared, scenario, value, only=only)
            error = value
        evaluation = pipeline.evaluate(cand, n_samples=1, seed=0, nominal=True)
        return _point(scenario, error, evaluation), evaluation, cand

    return run


def single_duration_requirements(
    candidate: Candidate, settings: StrictSettings | None = None
) -> dict[str, float | None]:
    """Longest duration (s) of each unknown duration alone, every unknown error perfect and
    every other unknown duration zero: how fast an undemonstrated step must be."""
    settings = settings or StrictSettings()
    prepared = prepare(
        candidate,
        control=settings.control,
        temperature_tolerance=settings.physics.temperature_tolerance,
    )
    if prepared.refusals:
        return {}
    pipeline = build_strict_pipeline(settings.physics)
    bound_point, _, _ = _runner(prepared, pipeline)("bound", 0.0)
    out: dict[str, float | None] = {}
    if bound_point.threshold_scale is None or bound_point.threshold_scale < 1.0:
        return {s.path: None for s in prepared.slots if s.kind is SlotKind.DURATION}
    # durations: the secant search probes 1 us first and stops at 10 ms (not limiting)
    duration_settings = StrictSettings(
        physics=settings.physics,
        control=settings.control,
        requirement_tolerance=settings.requirement_tolerance,
        max_requirement_steps=settings.max_requirement_steps + 4,
        probe_error=1e-6,
        max_error=1e-2,
    )
    for slot in prepared.slots:
        if slot.kind is not SlotKind.DURATION:
            continue
        run = _runner(prepared, pipeline, duration_slot=slot.path)
        out[slot.path] = solve_requirement(run, bound_point.threshold_scale, duration_settings)[0]
    return out


def solve_requirement(
    run: Runner, bound: float, settings: StrictSettings
) -> tuple[float | None, float | None, list[Point]]:
    """Common error of the unknowns at which the threshold scale is 1.

    Secant search on f = 1/scale (nearly linear in the unknown errors), bracketed
    once the threshold is crossed. Returns (requirement, scale there, points);
    the requirement is ``inf`` when even ``max_error`` keeps the design below
    threshold, None when no point could be evaluated.
    """
    points: list[Point] = []
    lo = (0.0, 1.0 / bound)  # (error, f) below threshold
    hi: tuple[float, float] | None = None  # (error, f) at or above threshold
    eps = min(settings.probe_error, settings.max_error)
    best: tuple[float, float] | None = None  # (error, scale) closest to f = 1
    for _ in range(settings.max_requirement_steps):
        point, _, _ = run("requirement", eps)
        points.append(point)
        scale = point.threshold_scale
        f = math.inf if scale is None or scale <= 0 else 1.0 / scale
        if scale is not None and (best is None or abs(f - 1.0) < abs(1.0 / best[1] - 1.0)):
            best = (eps, scale)
        if abs(f - 1.0) <= settings.requirement_tolerance:
            return eps, scale, points
        if f < 1.0:
            lo = (eps, f) if eps > lo[0] else lo
        else:
            hi = (eps, f) if hi is None or eps < hi[0] else hi
        if hi is None:
            if eps >= settings.max_error:
                return math.inf, scale, points
            slope = (lo[1] - 1.0 / bound) / lo[0] if lo[0] > 0 else 0.0
            target = lo[0] + (1.0 - lo[1]) / slope if slope > 0 else math.inf
            eps = min(max(target, 1.5 * lo[0]), 10.0 * lo[0], settings.max_error)
        elif math.isinf(hi[1]):
            eps = math.sqrt(max(lo[0], 1e-6) * hi[0])  # geometric bisection
        else:
            eps = lo[0] + (1.0 - lo[1]) * (hi[0] - lo[0]) / (hi[1] - lo[1])
            eps = min(max(eps, lo[0] + 0.05 * (hi[0] - lo[0])), hi[0] - 0.05 * (hi[0] - lo[0]))
    if best is None:
        return None, None, points
    return best[0], best[1], points


DeviceHook = Callable[[Candidate, CandidateEvaluation, StrictResult], "DeviceScreenReport"]


def evaluate_strict(
    candidate: Candidate,
    settings: StrictSettings | None = None,
    *,
    requirement: bool = True,
    pipeline: Pipeline | None = None,
    device: DeviceHook | None = None,
) -> StrictResult:
    """Bound, requirement and data coverage of one design (see the module docstring).

    ``device``: device-level screens run on the bound evaluation and the strict result
    (:func:`alphaqchip.strict.device_screens.nc60_hook`); their report goes to
    :attr:`StrictResult.device`."""
    settings = settings or StrictSettings()
    prepared = prepare(
        candidate,
        control=settings.control,
        temperature_tolerance=settings.physics.temperature_tolerance,
    )
    base = StrictResult(
        name=candidate.name,
        candidate_id=candidate.id,
        control=settings.control,
        slots=prepared.slots,
        transferred=prepared.transferred,
        removed=prepared.removed,
        refusals=prepared.refusals,
    )
    if prepared.refusals:
        return base
    pipeline = pipeline or build_strict_pipeline(settings.physics)
    run = _runner(prepared, pipeline)
    bound_point, evaluation, cand = run("bound", 0.0)
    leaves, violations = audit(evaluation, cand)
    coverage = score(assess(cand, evaluation))
    result = StrictResult(
        **{
            **base.__dict__,
            "violations": tuple(violations),
            "bound": bound_point.threshold_scale,
            "t_round_s": bound_point.t_round_s,
            "channels": bound_point.channels,
            "coverage": (coverage.good, coverage.critical),
            "leaves": leaves,
            "flags": tuple(evaluation.flags),
            "points": (bound_point,),
        }
    )
    if not (violations or bound_point.threshold_scale is None):
        bound = bound_point.threshold_scale
        if requirement and bound >= 1.0 and result.error_slots:
            eps, scale, points = solve_requirement(run, bound, settings)
            result = StrictResult(
                **{
                    **result.__dict__,
                    "requirement": eps,
                    "requirement_scale": scale,
                    "points": (bound_point, *points),
                }
            )
    if device is not None and not violations:
        result = StrictResult(**{**result.__dict__, "device": device(cand, evaluation, result)})
    return result


def single_requirements(
    candidate: Candidate, settings: StrictSettings | None = None
) -> dict[str, float | None]:
    """Requirement of each unknown error alone, every other unknown at its bound.

    The largest error each undemonstrated part may have if everything else were
    perfect: an upper limit on that part (a design that needs several parts at
    once must meet the common requirement of :func:`evaluate_strict`).
    """
    settings = settings or StrictSettings()
    prepared = prepare(
        candidate,
        control=settings.control,
        temperature_tolerance=settings.physics.temperature_tolerance,
    )
    if prepared.refusals:
        return {}
    pipeline = build_strict_pipeline(settings.physics)
    bound_point, _, _ = _runner(prepared, pipeline)("bound", 0.0)
    if bound_point.threshold_scale is None or bound_point.threshold_scale < 1.0:
        return {s.path: None for s in prepared.slots if s.kind is SlotKind.ERROR}
    out: dict[str, float | None] = {}
    for slot in prepared.slots:
        if slot.kind is not SlotKind.ERROR:
            continue
        run = _runner(prepared, pipeline, only=frozenset({slot.path}))
        out[slot.path] = solve_requirement(run, bound_point.threshold_scale, settings)[0]
    return out
