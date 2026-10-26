"""Multi-objective search over N@C60 combinations with the strict evaluation.

Genome (one family, :class:`~alphaqchip.optimization.search_space.SearchSpace`):
design, data carrier, partner, host and the continuous design values; the
initialisation and readout routes and the partner distance are encoded as unit
floats and decoded into the options the chosen partner actually has, so every
genome maps to a buildable or explicitly invalid :class:`Combination`.

Objectives (all minimised; NSGA-II, :mod:`alphaqchip.optimization.evolutionary`):

1. ``-log10(bound)``: the threshold scale with every unknown at its optimistic limit;
2. ``-log10(requirement)``: how small every unknown error must be (designs ruled
   out by known data get the worst value, designs without unknown errors 0);
3. ``-coverage``: share of the dossier's critical aspects that are sourced,
   computed or set by design;
4. ``unknowns``: number of quantities nobody has measured that the cell needs.

Invalid genomes (geometry, data gaps) and refused designs count as constraint
violations with their reason. Every evaluation is logged.

Device screens (:mod:`alphaqchip.strict.device_screens`, ``SearchSettings.device_screens``):
``"report"`` adds them to every row; ``"enforce"`` (default) also makes a design that reaches
threshold in the bound but fails them a constraint violation, graded by how far it misses
(NSGA-II then prefers designs that miss by less); ``"off"`` skips them. Designs below
threshold are ranked by the bound as before and keep their screen report.
"""

from __future__ import annotations

import json
import math
import time
import warnings
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np

from alphaqchip.evaluation.settings import CircuitQECSettings, ToyPhysicsSettings
from alphaqchip.optimization.evolutionary import NSGA2, EvaluatedPoint
from alphaqchip.optimization.pareto import pareto_mask
from alphaqchip.optimization.search_space import (
    CategoricalVariable,
    FamilySpace,
    FloatVariable,
    Genome,
    IntVariable,
    SearchSpace,
)
from alphaqchip.strict.device_screens import ScreenSettings, nc60_hook
from alphaqchip.strict.evaluate import StrictResult, StrictSettings, evaluate_strict, strict_physics
from alphaqchip.strict.inputs import SlotKind
from alphaqchip.strict.nc60 import (
    DESIGNS,
    Combination,
    CombinationError,
    Library,
    build,
    coupling_summary,
    load_library,
    normalise,
)

WORST_REQUIREMENT = 1e-6  # stand-in for "ruled out" in the requirement objective
FLOOR_BOUND = 1e-3


# ------------------------------------------------------------------ space
def evaluable_partners(lib: Library) -> list[str]:
    """Partners whose spin parameters are known (the others are data gaps)."""
    return sorted(k for k, p in lib.partners.items() if p.g_iso is not None)


#: designs with the N@C60 molecule (the partner-only design is a reference, evaluated apart)
NC60_DESIGNS = tuple(d for d in DESIGNS if d != "partner")


def search_space(
    lib: Library,
    *,
    designs: Sequence[str] = NC60_DESIGNS,
    temperature: tuple[float, float] = (250.0, 300.0),
) -> SearchSpace:
    partners = evaluable_partners(lib)
    variables: list[FloatVariable | IntVariable | CategoricalVariable] = [
        CategoricalVariable(path="design", choices=list(designs)),
        CategoricalVariable(path="data", choices=["nucleus", "electron"]),
        CategoricalVariable(path="partner", choices=partners),
        CategoricalVariable(path="host", choices=sorted(lib.hosts)),
        CategoricalVariable(path="coupler_detuning", choices=["hyperfine", "gradient"]),
        FloatVariable(path="init_u", low=0.0, high=1.0),
        FloatVariable(path="readout_u", low=0.0, high=1.0),
        FloatVariable(path="distance_u", low=0.0, high=1.0),
        FloatVariable(path="pitch_nm", low=1.0, high=40.0, log=True, unit="nm"),
        FloatVariable(path="field_T", low=0.05, high=1.0, log=True, unit="T"),
        FloatVariable(path="temperature_K", low=temperature[0], high=temperature[1], unit="K"),
    ]
    seeds: list[dict[str, Any]] = []
    for design in designs:
        for partner in partners if design != "molecule" else partners[:1]:
            for data in ("nucleus", "electron") if design != "partner" else ("electron",):
                seeds.append({"design": design, "partner": partner, "data": data})
    family = FamilySpace(architecture="strict/nc60_combination", variables=variables, seeds=seeds)
    return SearchSpace(families=[family], family_switch_rate=0.0)


def _pick(options: Sequence[str], u: float) -> str:
    return options[min(int(u * len(options)), len(options) - 1)]


def decode(values: dict[str, Any], lib: Library, selectivity: float = 10.0) -> Combination:
    """The combination a genome stands for (routes and distance mapped into the partner's
    options); raises CombinationError for an invalid genome."""
    design = values["design"]
    partner_key = values["partner"] if design != "molecule" else None
    init, readout, distance = "thermal", "direct", None
    if partner_key is not None:
        p = lib.partners[partner_key]
        inits = p.init_routes() + (["thermal"] if design == "mol_proc" else [])
        reads = p.readout_routes() + (["direct"] if design == "mol_proc" else [])
        init, readout = _pick(inits, values["init_u"]), _pick(reads, values["readout_u"])
        if design == "mol_proc" and init == "thermal" and readout == "direct":
            readout = reads[0]
        geo = p.geometry
        u = float(values["distance_u"])
        if geo.kind == "layers":
            distance = float(min(int(u * geo.max_layers), geo.max_layers - 1))
        else:
            distance = geo.min_nm + u * (geo.max_nm - geo.min_nm)
    combo = Combination(
        design=design,
        data=values["data"],
        host=values["host"],
        partner=partner_key,
        init=init,
        readout=readout,
        pitch_nm=float(values["pitch_nm"]),
        partner_distance=distance,
        field_T=float(values["field_T"]),
        temperature_K=float(values["temperature_K"]),
        selectivity=selectivity,
        coupler_detuning=values.get("coupler_detuning", "hyperfine"),
    )
    return normalise(combo, lib)


def combo_key(combo: Combination) -> str:
    """Key of a combination with continuous values to 3 significant digits (deduplication)."""
    data = combo.model_dump(mode="json")
    for k, v in data.items():
        if isinstance(v, float):
            data[k] = float(f"{v:.3g}")
    return json.dumps(data, sort_keys=True)


# ------------------------------------------------------------- evaluation
@dataclass(frozen=True)
class SearchSettings:
    target_errors: int = 300
    circuit_seed: int = 0
    control: str = "demonstrated"
    coherence_policy: str = "dd"
    extra_hosts_path: str | None = None
    library_path: str | None = None
    device_screens: Literal["off", "report", "enforce"] = "enforce"
    screen_detail: Literal["fast", "full"] = "fast"
    screen_qec: Literal["never", "candidates", "always"] = "candidates"

    def screens(self) -> ScreenSettings:
        return ScreenSettings(detail=self.screen_detail, qec=self.screen_qec)

    def strict(self) -> StrictSettings:
        circuit = CircuitQECSettings(target_errors=self.target_errors, seed=self.circuit_seed)
        physics = strict_physics(
            ToyPhysicsSettings(coherence_policy=self.coherence_policy),  # type: ignore[arg-type]
            circuit,
        )
        return StrictSettings(physics=physics, control=self.control)  # type: ignore[arg-type]


_LIBRARY: Library | None = None


def library_for(settings: SearchSettings) -> Library:
    global _LIBRARY
    if _LIBRARY is None:
        extra = None
        if settings.extra_hosts_path:
            extra = json.loads(Path(settings.extra_hosts_path).read_text())
        kwargs: dict[str, Any] = {"extra_hosts": extra}
        if settings.library_path:
            kwargs["path"] = settings.library_path
        _LIBRARY = load_library(**kwargs)
    return _LIBRARY


def result_row(
    combo: Combination, result: StrictResult, walltime: float, lib: Library | None = None
) -> dict[str, Any]:
    kinds = {k.value: sum(1 for s in result.slots if s.kind is k) for k in SlotKind}
    slots = [{"path": s.path, "kind": s.kind.value, "reason": s.reason} for s in result.slots]
    couplings = coupling_summary(combo, lib)
    if combo.coupler_detuning == "gradient":  # a design element the data do not provide
        gradient = couplings["gradient_needed_mT_per_nm"]
        slots.append(
            {
                "path": "field gradient between neighbouring cells",
                "kind": "design_unknown",
                "reason": f"not in the data; >= {gradient:.3g} mT/nm needed for a secular CZ"
                if gradient is not None
                else "not in the data",
            }
        )
        kinds["design_unknown"] = 1
    return {
        **couplings,
        "key": combo_key(combo),
        "combination": combo.model_dump(mode="json"),
        "label": combo.label,
        "valid": True,
        "evaluable": result.evaluable,
        "verdict": result.verdict,
        "bound": result.bound,
        "requirement": result.requirement,
        "requirement_scale": result.requirement_scale,
        "coverage": list(result.coverage),
        "coverage_fraction": result.coverage_fraction,
        "unknowns": len(slots),
        "unknowns_by_kind": kinds,
        "slots": slots,
        "transferred": list(result.transferred),
        "refusals": list(result.refusals),
        "violations": list(result.violations),
        "t_round_s": result.t_round_s,
        "channels": result.channels,
        "walltime_s": walltime,
        "candidate_status": result.candidate_status,
        "device": None if result.device is None else result.device.to_dict(),
    }


def evaluate_combination(combo_json: dict[str, Any], settings: SearchSettings) -> dict[str, Any]:
    """Build and strictly evaluate one combination (runs in a worker process)."""
    lib = library_for(settings)
    combo = Combination.model_validate(combo_json)
    start = time.perf_counter()
    try:
        candidate = build(combo, lib)
    except CombinationError as exc:
        return {
            "key": combo_key(combo),
            "combination": combo_json,
            "label": combo.label,
            "valid": False,
            "reason": str(exc),
        }
    strict = settings.strict()
    hook = (
        None
        if settings.device_screens == "off"
        else nc60_hook(combo, lib, settings.screens(), strict.physics)
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # diagnostics with zero durations
        result = evaluate_strict(candidate, strict, device=hook)
    row = result_row(combo, result, time.perf_counter() - start, lib)
    row["device_screens_mode"] = settings.device_screens
    return row


def objectives(row: dict[str, Any]) -> tuple[np.ndarray, float, str | None]:
    """(F, violation, reason) of an evaluation row."""
    worst = np.array([-math.log10(FLOOR_BOUND), -math.log10(WORST_REQUIREMENT), 0.0, 50.0])
    if not row.get("valid", False):
        return worst, 1.0, row.get("reason")
    if not row.get("evaluable", False):
        reason = (row.get("refusals") or row.get("violations") or ["not evaluable"])[0]
        return worst, 1.0, reason
    bound = max(float(row["bound"]), FLOOR_BOUND)
    req = row.get("requirement")
    if bound < 1.0:
        req_value = WORST_REQUIREMENT
    elif req is None:
        req_value = (
            1.0 if not any(s["kind"] == "error" for s in row["slots"]) else WORST_REQUIREMENT
        )
    else:
        req_value = 1.0 if math.isinf(float(req)) else max(float(req), WORST_REQUIREMENT)
    f = np.array(
        [
            -math.log10(bound),
            -math.log10(req_value),
            -float(row["coverage_fraction"]),
            float(row["unknowns"]),
        ]
    )
    # enforced screens decide which designs that reach threshold in the bound count as
    # candidates (those below threshold are ranked by the bound and keep their report)
    device = row.get("device")
    if (
        row.get("device_screens_mode") == "enforce"
        and device
        and not device["passed"]
        and bound >= 1.0
    ):
        return f, float(device["violation"]), "device screens: " + device["verdict"]
    return f, 0.0, None


class Evaluator:
    """Decode genomes, evaluate unseen combinations in parallel, log every row."""

    def __init__(
        self,
        lib: Library,
        settings: SearchSettings,
        *,
        workers: int,
        log_path: Path,
        on_row: Callable[[dict[str, Any]], None] | None = None,
    ) -> None:
        self.lib = lib
        self.settings = settings
        self.pool = ProcessPoolExecutor(max_workers=workers)
        self.cache: dict[str, dict[str, Any]] = {}
        self.log_path = log_path
        self.on_row = on_row
        if log_path.exists():  # resume: reuse logged evaluations
            for line in log_path.read_text().splitlines():
                row = json.loads(line)
                self.cache[row["key"]] = row

    def close(self) -> None:
        self.pool.shutdown()

    def rows(self) -> list[dict[str, Any]]:
        return list(self.cache.values())

    def __call__(self, genomes: Sequence[Genome], generation: int) -> list[EvaluatedPoint]:
        decoded: list[tuple[Genome, Combination | None, str | None]] = []
        for g in genomes:
            try:
                decoded.append((g, decode(g.values, self.lib), None))
            except CombinationError as exc:
                decoded.append((g, None, str(exc)))
        todo = {
            combo_key(c): c
            for _, c, _ in decoded
            if c is not None and combo_key(c) not in self.cache
        }
        futures = {
            key: self.pool.submit(evaluate_combination, c.model_dump(mode="json"), self.settings)
            for key, c in todo.items()
        }
        with self.log_path.open("a") as log:
            for key, fut in futures.items():
                row = fut.result()
                row["generation"] = generation
                self.cache[key] = row
                log.write(json.dumps(row, default=str) + "\n")
                if self.on_row is not None:
                    self.on_row(row)
        points = []
        for g, combo, reason in decoded:
            if combo is None:
                f, violation, why = objectives({"valid": False, "reason": reason})
                key = g.key
            else:
                key = combo_key(combo)
                f, violation, why = objectives(self.cache[key])
            points.append(
                EvaluatedPoint(
                    genome=g,
                    candidate_id=key,
                    F=f,
                    violation=violation,
                    feasible=violation == 0.0,
                    generation=generation,
                    reason=why,
                )
            )
        return points


def run_search(
    lib: Library,
    settings: SearchSettings,
    *,
    population: int,
    generations: int,
    workers: int,
    out: Path,
    seed: int = 0,
    progress: Callable[[str], None] = print,
) -> list[dict[str, Any]]:
    """NSGA-II over the combination space; returns every evaluated row."""
    out.mkdir(parents=True, exist_ok=True)
    space = search_space(lib)
    evaluator = Evaluator(lib, settings, workers=workers, log_path=out / "evaluations.jsonl")

    def on_generation(
        gen: int, pop: list[EvaluatedPoint], archive: list[EvaluatedPoint], _: Any
    ) -> None:
        rows = evaluator.rows()
        valid = [r for r in rows if r.get("evaluable")]
        above = [r for r in valid if (r.get("bound") or 0) >= 1.0]
        screened = [r for r in above if r.get("candidate_status") in ("candidate", "conditional")]
        best = max((r["bound"] for r in valid), default=float("nan"))
        progress(
            f"generation {gen}: {len(rows)} combinations evaluated, {len(valid)} evaluable, "
            f"{len(above)} reach threshold in the bound, {len(screened)} of them pass the "
            f"device screens, best bound {best:.3g}"
        )

    engine = NSGA2(
        space,
        evaluator,
        population_size=population,
        rng=np.random.default_rng(seed),
        on_generation=on_generation,
    )
    try:
        engine.run(generations)
    finally:
        evaluator.close()
    return evaluator.rows()


def pareto_rows(rows: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    """Non-dominated evaluable rows (objectives as in :func:`objectives`)."""
    good = [r for r in rows if r.get("evaluable")]
    if not good:
        return []
    F = np.array([objectives(r)[0] for r in good])
    mask = pareto_mask(F)
    return [r for r, keep in zip(good, mask, strict=True) if keep]
