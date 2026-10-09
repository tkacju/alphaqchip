"""Inputs of a strict (placeholder-free) evaluation: status, unknown slots, stand-ins.

Every input of a design gets a status from its provenance:

============  =================================================================
measured      literature, experiment or physical constant
transferred   measured, but under other conditions than used here; the
              provenance names them in ``conditions["transferred_from"]``
computed      simulation, or derived from other values
design        a design choice
stand_in      a bound or requirement value put in place of an unknown
unknown       toy, heuristic, expert estimate or surrogate
============  =================================================================

An unknown is never filled in with a guess. :func:`prepare` lists each unknown
the cell depends on as a *slot*: values with an unknown status, and values the
design leaves out although its cell needs them (a gate without a measured error
or control error, a readout without a measured error, coherence not measured,
crosstalk not characterised). :func:`substitute` then fills every slot with an
explicit, labelled stand-in for one scenario:

* ``bound``: errors 0, durations 0, coherence unlimited (``SourceType.BOUND``).
  The best the design can do with what is known.
* ``requirement``: every unknown error at one common value (``SourceType.REQUIREMENT``),
  durations and coherence as in the bound.

Quantities the evaluation cannot bound (spin parameters, couplings, geometry,
operating conditions) must be known; :func:`prepare` refuses the design otherwise.
Fabrication, cost and scale-out inputs are outside the strict evaluation and are
removed.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import StrEnum
from typing import Any, Literal

from pydantic import BaseModel

from alphaqchip.core.enums import InitializationMechanism, OperationKind, SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.models import (
    Candidate,
    CoherenceProperties,
    Component,
    CostInputs,
    ManufacturingSpec,
    Operation,
    ScalingSpec,
)
from alphaqchip.core.provenance import Provenance
from alphaqchip.evaluation.context import expand_operations

#: Provenance condition naming where a measured value was obtained when it is used
#: under other conditions (another host, temperature or geometry).
TRANSFERRED_FROM = "transferred_from"

#: Coherence time standing in for "unlimited" (a finite value keeps the relaxation and
#: hyperfine-dephasing terms that are computed from known data).
UNLIMITED_COHERENCE_S = 1.0e6

Scenario = Literal["bound", "requirement"]
ControlPolicy = Literal["demonstrated", "requirement"]


class InputStatus(StrEnum):
    MEASURED = "measured"
    TRANSFERRED = "transferred"
    COMPUTED = "computed"
    DESIGN = "design"
    STAND_IN = "stand_in"
    UNKNOWN = "unknown"


_STATUS = {
    SourceType.LITERATURE: InputStatus.MEASURED,
    SourceType.EXPERIMENT: InputStatus.MEASURED,
    SourceType.PHYSICAL_CONSTANT: InputStatus.MEASURED,
    SourceType.SIMULATION: InputStatus.COMPUTED,
    SourceType.DERIVED: InputStatus.COMPUTED,
    SourceType.DESIGN_CHOICE: InputStatus.DESIGN,
    SourceType.BOUND: InputStatus.STAND_IN,
    SourceType.REQUIREMENT: InputStatus.STAND_IN,
}


def input_status(provenance: Provenance) -> InputStatus:
    """Status of a value from its provenance (toy, heuristic, expert, surrogate: unknown)."""
    if provenance.contains_toy:
        return InputStatus.UNKNOWN
    status = _STATUS.get(provenance.source_type, InputStatus.UNKNOWN)
    if status is InputStatus.MEASURED and provenance.conditions.get(TRANSFERRED_FROM):
        return InputStatus.TRANSFERRED
    return status


def _unknown(est: Estimate | None) -> bool:
    return est is not None and input_status(est.provenance) is InputStatus.UNKNOWN


def _why(est: Estimate | None) -> str:
    if est is None:
        return "not given"
    prov = est.provenance
    return f"{prov.source_type.value} value" + (f" ({prov.notes})" if prov.notes else "")


class SlotKind(StrEnum):
    ERROR = "error"  # an error probability: 0 (bound) or the requirement value
    DURATION = "duration"  # a duration: 0 (bound)
    COHERENCE = "coherence"  # coherence of a component: unlimited (bound)


@dataclass(frozen=True)
class Slot:
    """One unknown the cell depends on, and where its stand-in goes."""

    path: str  # candidate path of the stand-in (a component's coherence block for COHERENCE)
    kind: SlotKind
    reason: str
    fields: tuple[str, ...] = ()  # COHERENCE: unknown fields ('T1', 'T2', or 'all')


@dataclass(frozen=True)
class Prepared:
    """A design ready for strict evaluation (out-of-scope inputs removed)."""

    candidate: Candidate
    slots: tuple[Slot, ...]
    transferred: tuple[str, ...]  # input paths measured under other conditions
    removed: tuple[str, ...]  # out-of-scope inputs taken out (fabrication, cost, scale-out)
    refusals: tuple[str, ...]  # unknowns that cannot be bounded: not evaluable if any


# ------------------------------------------------------------------ paths
_TOKEN = re.compile(r"([A-Za-z_][A-Za-z_0-9]*)(?:\[([^\]]+)\])?")


def _tokens(path: str) -> list[tuple[str, str | None]]:
    parts = [m.groups() for m in _TOKEN.finditer(path)]
    if not parts or ".".join(n + (f"[{k}]" if k else "") for n, k in parts) != path:
        raise KeyError(f"cannot parse candidate path {path!r}")
    return [(name, key or None) for name, key in parts]


def _index(items: list[Any], key: str) -> int:
    for i, item in enumerate(items):
        if getattr(item, "id", None) == key or getattr(item, "name", None) == key:
            return i
    if key.isdigit() and int(key) < len(items):
        return int(key)
    raise KeyError(key)


def get_at(model: BaseModel, path: str) -> Any:
    """The value at a candidate path as written by ``Candidate.iter_estimates``."""
    obj: Any = model
    for name, key in _tokens(path) if path else []:
        obj = getattr(obj, name)
        if key is not None:
            obj = obj[key] if isinstance(obj, dict) else obj[_index(list(obj), key)]
    return obj


def replace_at(model: BaseModel, path: str, value: Any) -> Any:
    """A copy of ``model`` with the value at ``path`` replaced (frozen models are copied)."""
    return _replace(model, _tokens(path), value)


def _join(tokens: list[tuple[str, str | None]]) -> str:
    return ".".join(n + (f"[{k}]" if k is not None else "") for n, k in tokens)


def drop_at(model: BaseModel, path: str) -> tuple[Any, str]:
    """A copy of ``model`` without the value at ``path``: the nearest optional field that
    contains it is set to None. Returns the copy and the path that was cleared."""
    tokens = _tokens(path)
    while tokens:
        name, key = tokens[-1]
        if key is not None:  # an element of a tuple or dict: consider the whole field
            tokens = [*tokens[:-1], (name, None)]
            continue
        parent = get_at(model, _join(tokens[:-1])) if len(tokens) > 1 else model
        info = type(parent).model_fields.get(name) if isinstance(parent, BaseModel) else None
        if info is not None and not info.is_required():
            return _replace(model, tokens, None), _join(tokens)
        tokens = tokens[:-1]
    raise KeyError(f"no optional field contains {path!r}")


def _replace(obj: Any, tokens: list[tuple[str, str | None]], value: Any) -> Any:
    (name, key), rest = tokens[0], tokens[1:]
    child = getattr(obj, name)
    if key is None:
        new = value if not rest else _replace(child, rest, value)
    elif isinstance(child, dict):
        new = dict(child)
        new[key] = value if not rest else _replace(child[key], rest, value)
    else:
        items = list(child)
        i = _index(items, key)
        items[i] = value if not rest else _replace(items[i], rest, value)
        new = tuple(items)
    return obj.model_copy(update={name: new})


# ------------------------------------------------------------------ prepare
_OUT_OF_SCOPE = ("manufacturing", "cost_inputs", "scaling", "parts")


def _strip(cand: Candidate, removed: list[str]) -> Candidate:
    """Remove fabrication, cost and scale-out inputs and unknown values outside the cell
    physics (they never reach a strict result)."""
    defaults: dict[str, Any] = {
        "manufacturing": ManufacturingSpec(),
        "cost_inputs": CostInputs(),
        "scaling": ScalingSpec(),
        "parts": (),
    }
    update = {k: v for k, v in defaults.items() if getattr(cand, k) != v}
    removed += sorted(update)
    cand = cand.model_copy(update=update)
    for path, est in list(cand.iter_estimates()):
        outside = path.startswith("integration.") or path.endswith(".max_operating_temperature")
        budget = path in ("error_budget.correlated_error", "error_budget.idle_error_per_round")
        if (outside or budget) and _unknown(est):
            cand = replace_at(cand, path, None)
            removed.append(path)
    return cand


def _stage_temperature(cand: Candidate, comp: Component) -> float:
    stage = comp.thermal_stage or cand.conditions.temperature
    return stage.magnitude("K")


def _coherence_slots(
    cand: Candidate,
    comp: Component,
    tolerance: float,
    slots: dict[str, Slot],
    refusals: list[str],
) -> None:
    path = f"components[{comp.id}].coherence"
    coh = comp.coherence
    if coh is None:
        slots[path] = Slot(path, SlotKind.COHERENCE, "no coherence data", ("all",))
        return
    t2_fields = ("T2_star", "T2_hahn", "T2_DD")
    context_unknown = _unknown(coh.reference_temperature)
    scaling = coh.temperature_scaling
    if coh.reference_temperature is not None:
        t_ref = coh.reference_temperature.magnitude("K")
        if abs(_stage_temperature(cand, comp) - t_ref) > tolerance * t_ref:
            # extrapolated: only a measured Orbach law with a known gap is a known relation
            # (no law, or the power law, is a TOY extrapolation in toy_stages)
            measured_law = (
                scaling is not None
                and scaling.process == "orbach"
                and not _unknown(scaling.orbach_gap)
            )
            context_unknown = context_unknown or not measured_law
    if context_unknown:
        slots[path] = Slot(
            path,
            SlotKind.COHERENCE,
            "coherence at the operating temperature unknown (measurement temperature or "
            "temperature law not known)",
            ("all",),
        )
        return
    if coh.bath is not None and _unknown(coh.bath.bath_limited_fraction):
        material = cand.materials[coh.bath.material or comp.material]
        conc = material.isotope_fraction(coh.bath.element, coh.bath.mass_number)
        if abs(conc - coh.bath.reference_fraction) > 1e-12:
            refusals.append(
                f"{path}.bath.bath_limited_fraction: unknown, and the isotope fraction differs "
                "from the reference; compute the bath limit (scripts/cce_t2.py)"
            )
    unknown: list[str] = []
    reasons: list[str] = []
    if coh.T1 is None:
        unknown.append("T1")
        reasons.append("T1 not measured")
    elif _unknown(coh.T1):
        unknown.append("T1")
        reasons.append(f"T1: {_why(coh.T1)}")
    given_t2 = [f for f in t2_fields if getattr(coh, f) is not None]
    bad_t2 = [f for f in given_t2 if _unknown(getattr(coh, f))]
    if not given_t2 or len(bad_t2) == len(given_t2):
        unknown.append("T2")
        reasons.append(
            "T2 not measured" if not given_t2 else "T2: " + _why(getattr(coh, bad_t2[0]))
        )
    elif bad_t2:
        unknown += bad_t2  # other T2 values are known; the unknown ones are dropped
        reasons.append(f"{', '.join(bad_t2)}: {_why(getattr(coh, bad_t2[0]))}")
    if unknown:
        slots[path] = Slot(path, SlotKind.COHERENCE, "; ".join(reasons), tuple(unknown))


def _operation_slots(
    cand: Candidate,
    op: Operation,
    control: ControlPolicy,
    slots: dict[str, Slot],
    refusals: list[str],
) -> None:
    p = f"operations[{op.name}]"

    def add(attr: str, kind: SlotKind, reason: str) -> None:
        slots[f"{p}.{attr}"] = Slot(f"{p}.{attr}", kind, reason)

    def control_slot(missing_reason: str) -> None:
        if op.control_error is None:
            add("control_error", SlotKind.ERROR, missing_reason)
        elif _unknown(op.control_error):
            add("control_error", SlotKind.ERROR, _why(op.control_error))
        elif control == "requirement":
            add("control_error", SlotKind.ERROR, "measured control error treated as improvable")

    for attr in ("leakage", "crosstalk", "erasure_fraction"):
        est = getattr(op, attr)
        if _unknown(est):
            if attr == "erasure_fraction":
                refusals.append(f"{p}.erasure_fraction: {_why(est)}")
            else:
                add(attr, SlotKind.ERROR, _why(est))
    kind = op.kind
    if kind in (OperationKind.GATE_1Q, OperationKind.GATE_2Q):
        if op.error is not None:
            if _unknown(op.error):
                add("error", SlotKind.ERROR, _why(op.error))
        else:
            control_slot("control error not measured")
        if op.duration is not None:
            if _unknown(op.duration):
                add("duration", SlotKind.DURATION, _why(op.duration))
        elif kind is OperationKind.GATE_1Q:
            if op.rabi_frequency is None:
                add("duration", SlotKind.DURATION, "no duration and no drive strength")
            elif _unknown(op.rabi_frequency):
                add("duration", SlotKind.DURATION, f"drive strength: {_why(op.rabi_frequency)}")
        elif op.coupling is None:
            add("duration", SlotKind.DURATION, "no duration and no coupling")
        else:
            coup = cand.coupling(op.coupling)
            if coup.mechanism.value == "hyperfine":
                add(
                    "duration",
                    SlotKind.DURATION,
                    "selective-pulse duration not given (the default factor is a TOY rule)",
                )
            elif coup.strength is None and coup.tensor is None and coup.distance is None:
                refusals.append(f"couplings[{coup.id}]: no strength, tensor or distance")
    elif kind is OperationKind.READOUT:
        if op.photon_counting is not None:
            pc = op.photon_counting
            for attr in ("mean_counts_bright", "mean_counts_dark", "time_per_repetition"):
                est = getattr(pc, attr)
                if _unknown(est):
                    refusals.append(f"{p}.photon_counting.{attr}: {_why(est)}")
        else:
            if op.error is None:
                add("error", SlotKind.ERROR, "readout error not measured")
            elif _unknown(op.error):
                add("error", SlotKind.ERROR, _why(op.error))
            if op.duration is None:
                add("duration", SlotKind.DURATION, "readout duration not measured")
            elif _unknown(op.duration):
                add("duration", SlotKind.DURATION, _why(op.duration))
        if _unknown(op.control_error):
            add("control_error", SlotKind.ERROR, _why(op.control_error))
    elif kind is OperationKind.INITIALIZATION:
        if op.initialization is InitializationMechanism.THERMAL:
            if op.duration is None:
                add("duration", SlotKind.DURATION, "thermalisation time not given")
            elif _unknown(op.duration):
                add("duration", SlotKind.DURATION, _why(op.duration))
            return
        if op.source_operations:  # error = control error of the transfer
            control_slot("transfer loss not measured")
            if _unknown(op.duration):
                add("duration", SlotKind.DURATION, _why(op.duration))
            return
        if op.error is None:
            add("error", SlotKind.ERROR, "initialisation error not measured")
        elif _unknown(op.error):
            add("error", SlotKind.ERROR, _why(op.error))
        if op.duration is None:
            add("duration", SlotKind.DURATION, "initialisation duration not measured")
        elif _unknown(op.duration):
            add("duration", SlotKind.DURATION, _why(op.duration))
    else:  # heralded entanglement: needs a measured or computed link fidelity and rate
        if op.coupling is None:
            refusals.append(f"{p}: heralded link without coupling")
            return
        coup = cand.coupling(op.coupling)
        for attr in ("link_fidelity", "attempt_rate", "success_probability", "strength"):
            est = getattr(coup, attr)
            if _unknown(est):
                refusals.append(f"couplings[{coup.id}].{attr}: {_why(est)}")
        if coup.link_fidelity is None:
            refusals.append(f"couplings[{coup.id}].link_fidelity: not given")
        control_slot("control error not measured")


def prepare(
    candidate: Candidate,
    *,
    control: ControlPolicy = "demonstrated",
    temperature_tolerance: float = 0.01,
) -> Prepared:
    """Strip out-of-scope inputs and list the unknowns the cell depends on.

    ``control="requirement"`` also treats measured control errors as unknown (to ask what
    the physics allows with improvable control); measured total errors stay.
    """
    removed: list[str] = []
    cand = _strip(candidate, removed)
    slots: dict[str, Slot] = {}
    refusals: list[str] = []
    for name in expand_operations(cand, sorted(cand.cell.operation_names())):
        _operation_slots(cand, cand.operation(name), control, slots, refusals)
    active = cand.active_components()
    for comp in active:
        _coherence_slots(cand, comp, temperature_tolerance, slots, refusals)
    active_ids = {c.id for c in active}
    used_couplings = {cand.operation(n).coupling for n in cand.cell.operation_names()} | {
        c.id
        for c in cand.couplings
        if c.mechanism.value == "hyperfine" and (c.source in active_ids or c.target in active_ids)
    }
    for path, est in cand.iter_estimates():
        if not _unknown(est):
            continue
        component = re.match(r"components\[([^\]]+)\]\.spin\.", path)
        coupling = re.match(r"couplings\[([^\]]+)\]\.", path)
        needed = (
            (component is not None and component.group(1) in active_ids)
            or (coupling is not None and coupling.group(1) in used_couplings)
            or path.startswith("conditions.")
        )
        if needed:
            refusals.append(f"{path}: {_why(est)} (must be known)")
    for coup_id in sorted(c for c in used_couplings if c is not None):
        coup = cand.coupling(coup_id)
        if coup.mechanism.value != "magnetic_dipolar" or coup.strength is not None:
            continue
        for end in (coup.source, coup.target):
            comp = cand.component(end)
            spin = comp.spin
            electron = comp.dof.value == "electron_spin"
            if electron and (spin is None or (spin.g_iso is None and spin.g_tensor is None)):
                refusals.append(
                    f"components[{end}].spin.g_iso: not known; the dipolar coupling "
                    f"{coup_id} needs it (the free-electron value would be an assumption)"
                )
    budget = cand.error_budget
    if budget.crosstalk is None:
        path = "error_budget.crosstalk"
        slots[path] = Slot(path, SlotKind.ERROR, "crosstalk not characterised")
    elif _unknown(budget.crosstalk):
        path = "error_budget.crosstalk"
        slots[path] = Slot(path, SlotKind.ERROR, _why(budget.crosstalk))
    cand = _drop_unused(cand, slots, refusals, removed)
    transferred = [
        path
        for path, est in cand.iter_estimates()
        if input_status(est.provenance) is InputStatus.TRANSFERRED
    ]
    return Prepared(
        candidate=cand,
        slots=tuple(slots.values()),
        transferred=tuple(transferred),
        removed=tuple(removed),
        refusals=tuple(dict.fromkeys(refusals)),
    )


def _drop_unused(
    cand: Candidate, slots: dict[str, Slot], refusals: list[str], removed: list[str]
) -> Candidate:
    """Take out unknown values the evaluated cell does not use (operations outside the cell,
    inactive components, control errors overridden by a measured total error)."""
    covered = {s.path for s in slots.values() if s.kind is not SlotKind.COHERENCE}
    blocks = {s.path: s for s in slots.values() if s.kind is SlotKind.COHERENCE}
    refused = {r.split(":", 1)[0] for r in refusals}
    for path, est in list(cand.iter_estimates()):
        if not _unknown(est) or path in covered or path in refused:
            continue
        block = next((b for b in blocks if path.startswith(b + ".")), None)
        if block is not None:
            fields = blocks[block].fields
            name = path[len(block) + 1 :].split(".")[0]
            if "all" in fields or name in fields or (name.startswith("T2") and "T2" in fields):
                continue  # replaced by the coherence stand-in
        cand, cleared = drop_at(cand, path)
        removed.append(f"{cleared} (unknown, not used by the evaluated cell)")
    return cand


# --------------------------------------------------------------- substitute
def stand_in_provenance(scenario: Scenario, kind: SlotKind, reason: str) -> Provenance:
    if scenario == "requirement" and kind is not SlotKind.COHERENCE:
        return Provenance(
            source_type=SourceType.REQUIREMENT,
            notes=f"strict requirement for an unknown input ({reason})",
        )
    return Provenance(
        source_type=SourceType.BOUND,
        notes=f"strict optimistic bound for an unknown input ({reason})",
    )


def _coherence_stand_in(coh: CoherenceProperties | None, slot: Slot, prov: Provenance) -> Any:
    unlimited = Estimate.exact(UNLIMITED_COHERENCE_S, "s", prov)
    if coh is None or "all" in slot.fields:
        return CoherenceProperties(T2_hahn=unlimited, T2_intrinsic=True)
    update: dict[str, Any] = {}
    if "T1" in slot.fields:
        update["T1"] = None  # missing T1: unlimited (the pipeline's optimistic default)
    if "T2" in slot.fields:
        update.update(T2_star=None, T2_hahn=unlimited, T2_DD=None, T2_intrinsic=True)
    for name in ("T2_star", "T2_hahn", "T2_DD"):
        if name in slot.fields:
            update[name] = None
    return coh.model_copy(update=update)


def substitute(
    prepared: Prepared,
    scenario: Scenario,
    error: float = 0.0,
    *,
    only: frozenset[str] | None = None,
    durations: dict[str, float] | None = None,
) -> Candidate:
    """The prepared design with every slot filled for ``scenario``.

    ``error`` is the requirement value of the unknown errors (ignored for the bound);
    ``only`` restricts it to these slot paths, the other errors stay at their bound.
    ``durations`` gives requirement values (s) for duration slots; the others stay 0.
    """
    if not 0.0 <= error <= 1.0:
        raise ValueError(f"error must lie in [0, 1], got {error}")
    durations = durations or {}
    cand = prepared.candidate
    for slot in prepared.slots:
        chosen = scenario == "requirement" and (only is None or slot.path in only)
        if slot.kind is SlotKind.DURATION:
            chosen = scenario == "requirement" and slot.path in durations
        prov = stand_in_provenance("requirement" if chosen else "bound", slot.kind, slot.reason)
        if slot.kind is SlotKind.ERROR:
            value = error if chosen else 0.0
            cand = replace_at(cand, slot.path, Estimate.exact(value, "", prov))
        elif slot.kind is SlotKind.DURATION:
            seconds = durations.get(slot.path, 0.0) if chosen else 0.0
            cand = replace_at(cand, slot.path, Estimate.exact(seconds, "s", prov))
        else:
            cand = replace_at(
                cand, slot.path, _coherence_stand_in(get_at(cand, slot.path), slot, prov)
            )
    return cand
