"""End-to-end dossier: every aspect of a design, in chain order, with its status.

The registry lists the aspects an end-to-end evaluation has to cover, from the
material to the logical qubit and the system, in the order the chain runs. For a
design and its evaluation, each aspect is resolved to the pipeline outputs or the
candidate inputs that represent it (for this design's data qubit, processor,
link, readout, ...) and gets a status from their provenance:

* SOURCED   measured / literature / tabulated, with a reference
* COMPUTED  computed by the pipeline or a simulator from non-toy inputs
* DESIGN    a design choice (a decision, not knowledge)
* HEURISTIC a rule of thumb or expert estimate
* TOY       a TOY value or a TOY rule somewhere upstream
* MISSING   not modelled (``impact`` says whether that is optimistic) or no data
* N/A       does not apply to this design

The end-to-end score is the share of applicable *critical* aspects (those that
can change the logical error or feasibility) that are SOURCED, COMPUTED or
DESIGN. A design is end-to-end only when no critical aspect is TOY or MISSING.
"""

from __future__ import annotations

import math
import re
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from enum import StrEnum
from typing import Any

from alphaqchip.core.enums import CouplingMechanism, DegreeOfFreedom, OperationKind, SourceType
from alphaqchip.core.estimate import Estimate


class Status(StrEnum):
    SOURCED = "sourced"
    COMPUTED = "computed"
    DESIGN = "design"
    HEURISTIC = "heuristic"
    TOY = "toy"
    MISSING = "missing"
    NA = "n/a"


GOOD = (Status.SOURCED, Status.COMPUTED, Status.DESIGN)


@dataclass(frozen=True)
class Roles:
    """Names of the parts of a design that aspects refer to."""

    data: str
    processor: str
    data_is_nuclear: bool
    link_op: str | None
    link_coupling: str | None
    local_2q_ops: tuple[str, ...]
    readout_ops: tuple[str, ...]
    init_ops: tuple[str, ...]
    single_ops: tuple[str, ...]
    hyperfine: tuple[str, ...]
    materials: tuple[str, ...]
    interface_ops: tuple[str, ...]

    @classmethod
    def of(cls, candidate: Any) -> Roles:
        cell = candidate.cell
        processor = cell.ancilla_component or cell.data_component
        link_op = link_coupling = None
        local = []
        for name in cell.two_qubit_gate:
            op = candidate.operation(name)
            if op.intercell and op.coupling is not None and link_op is None:
                link_op, link_coupling = name, op.coupling
            elif not op.intercell:
                local.append(name)
        data = candidate.component(cell.data_component)
        mats = {candidate.component(c).material for c in {cell.data_component, processor}}
        return cls(
            data=cell.data_component,
            processor=processor,
            data_is_nuclear=data.dof is DegreeOfFreedom.NUCLEAR_SPIN,
            link_op=link_op,
            link_coupling=link_coupling,
            local_2q_ops=tuple(dict.fromkeys(local)),
            readout_ops=tuple(
                dict.fromkeys(
                    n
                    for n in cell.measurement
                    if candidate.operation(n).kind is OperationKind.READOUT
                )
            ),
            init_ops=tuple(
                dict.fromkeys(
                    n
                    for n in cell.reset
                    if candidate.operation(n).kind is OperationKind.INITIALIZATION
                )
            ),
            single_ops=tuple(dict.fromkeys(cell.single_qubit_gate)),
            hyperfine=tuple(
                c.id for c in candidate.couplings if c.mechanism is CouplingMechanism.HYPERFINE
            ),
            materials=tuple(sorted(mats)),
            interface_ops=tuple(
                o.name for o in candidate.operations if "swap" in o.name or "interface" in o.name
            ),
        )


@dataclass(frozen=True)
class Aspect:
    id: str
    layer: str
    title: str
    critical: bool
    outputs: tuple[str, ...] = ()  # pipeline output keys, with {role} placeholders
    inputs: tuple[str, ...] = ()  # candidate input path regexes, with {role} placeholders
    impact: str = ""  # what leaving it out does (for MISSING)
    applies: Callable[[Roles, Any], bool] | None = None
    special: Callable[[Any, Any, Roles], tuple[Status, str, str] | None] | None = None


def _has_ops(attr: str) -> Callable[[Roles, Any], bool]:
    return lambda roles, cand: bool(getattr(roles, attr))


def _isotopes(candidate: Any, evaluation: Any, roles: Roles) -> tuple[Status, str, str]:
    enriched = [
        name
        for name in roles.materials
        if candidate.materials[name].isotopes  # explicit fractions: a design choice
    ]
    if enriched:
        return Status.DESIGN, "isotope fractions set by design", ", ".join(enriched)
    return Status.SOURCED, "natural abundance", "IUPAC isotope table (Harris et al. 2001)"


def _bath(candidate: Any, evaluation: Any, roles: Roles) -> tuple[Status, str, str] | None:
    for comp_id in (roles.processor, roles.data):
        coh = candidate.component(comp_id).coherence
        if coh is not None and coh.bath is not None:
            f = coh.bath.bath_limited_fraction
            if coh.bath.exponent_source is None:
                return (
                    Status.TOY,
                    f"f = {f.value:g}, exponent {coh.bath.exponent:g}",
                    "TOY default exponent",
                )
            status = Status.TOY if f.contains_toy else Status.COMPUTED
            return (
                status,
                f"f = {f.value:g}, exponent {coh.bath.exponent:g}",
                coh.bath.exponent_source,
            )
    return None


def _temperature_law(
    candidate: Any, evaluation: Any, roles: Roles
) -> tuple[Status, str, str] | None:
    for comp_id in (roles.processor, roles.data):
        coh = candidate.component(comp_id).coherence
        scaling = None if coh is None else coh.temperature_scaling
        if scaling is None:
            continue
        if scaling.process == "orbach" and scaling.orbach_gap is not None:
            gap = scaling.orbach_gap
            status = Status.TOY if gap.contains_toy else Status.SOURCED
            return status, f"Orbach, gap {gap.value:g} {gap.unit}", gap.provenance.reference or ""
        return Status.TOY, "power law T1 ~ T^-n", "TOY extrapolation"
    return None


def _readout_backaction(candidate: Any, evaluation: Any, roles: Roles) -> None:
    return None


def _qec_law(candidate: Any, evaluation: Any, roles: Roles) -> tuple[Status, str, str] | None:
    if "qec.circuit.threshold_scale" in evaluation.outputs:
        return None  # classified from the circuit-level output
    return Status.TOY, "toy law p_L = 0.1 (p_eff / 1 %)^((d+1)/2)", "use physics=circuit"


REGISTRY: tuple[Aspect, ...] = (
    # 1 material
    Aspect(
        "material.structure",
        "1 material",
        "host structure and density",
        False,
        inputs=(r"materials\[.*\]\.atom_number_density",),
        impact="nuclear-bath and density descriptors fall back to declared values",
    ),
    Aspect(
        "material.isotopes",
        "1 material",
        "isotopic composition (nuclear-spin bath)",
        True,
        special=_isotopes,
    ),
    Aspect(
        "material.stability",
        "1 material",
        "thermal / chemical stability",
        True,
        inputs=(
            r"components\[{processor}\]\.max_operating_temperature",
            r"components\[{data}\]\.max_operating_temperature",
        ),
    ),
    Aspect(
        "material.band_gap",
        "1 material",
        "band gap, transparency window",
        False,
        impact="charge-state and optical-window limits not checked (optimistic)",
    ),
    Aspect(
        "material.dielectric",
        "1 material",
        "dielectric constant, refractive index",
        False,
        impact="Stark shifts, charge noise and photon extraction not derived (optimistic)",
    ),
    Aspect(
        "material.phonons",
        "1 material",
        "phonon spectrum (spin-lattice relaxation)",
        True,
        special=_temperature_law,
        impact="T1 used only at its measured temperature",
    ),
    Aspect(
        "material.impurities",
        "1 material",
        "paramagnetic impurities, surface spins",
        True,
        impact="electron-spin baths and surface noise ignored (optimistic)",
    ),
    # 2 spin Hamiltonian
    Aspect(
        "spin.g",
        "2 spin Hamiltonian",
        "g-factor of the processor spin",
        False,
        inputs=(r"components\[{processor}\]\.spin\.g_(iso|tensor).*",),
    ),
    Aspect(
        "spin.zfs",
        "2 spin Hamiltonian",
        "zero-field splitting",
        False,
        inputs=(r"components\[{processor}\]\.spin\.zfs_[DE]",),
        applies=lambda r, c: (
            c.component(r.processor).spin is not None and c.component(r.processor).spin.spin >= 1
        ),
    ),
    Aspect(
        "spin.hyperfine",
        "2 spin Hamiltonian",
        "hyperfine couplings",
        True,
        inputs=(r"couplings\[{hyperfine}\]\.(strength|tensor.*)",),
        applies=_has_ops("hyperfine"),
    ),
    Aspect(
        "spin.frequency",
        "2 spin Hamiltonian",
        "qubit frequency at the operating field",
        False,
        outputs=("comp.{processor}.qubit_frequency",),
    ),
    Aspect(
        "spin.charge_state",
        "2 spin Hamiltonian",
        "charge-state stability",
        True,
        impact="charge-state conversion under illumination or bias not modelled (optimistic)",
    ),
    # 3 coherence
    Aspect(
        "coh.T1_processor",
        "3 coherence",
        "T1 of the processor spin",
        True,
        outputs=("comp.{processor}.T1",),
    ),
    Aspect(
        "coh.T2_processor",
        "3 coherence",
        "T2 of the processor spin",
        True,
        outputs=("comp.{processor}.T2_eff",),
    ),
    Aspect(
        "coh.T1_data",
        "3 coherence",
        "T1 of the data carrier",
        True,
        outputs=("comp.{data}.T1",),
        applies=lambda r, c: r.data != r.processor,
    ),
    Aspect(
        "coh.T2_data",
        "3 coherence",
        "T2 of the data carrier",
        True,
        outputs=("comp.{data}.T2_eff",),
        applies=lambda r, c: r.data != r.processor,
    ),
    Aspect(
        "coh.bath",
        "3 coherence",
        "nuclear-spin-bath limit (CCE)",
        True,
        special=_bath,
        impact="isotope engineering cannot be evaluated",
    ),
    Aspect(
        "coh.memory_dephasing",
        "3 coherence",
        "memory dephasing by electron flips",
        True,
        outputs=("comp.{data}.T2_hyperfine_limit",),
        applies=lambda r, c: r.data_is_nuclear,
    ),
    Aspect(
        "coh.electron_bath",
        "3 coherence",
        "electron-spin bath, spectral diffusion",
        True,
        impact="dipolar coupling to other electron spins ignored (optimistic)",
    ),
    # 4 optics and charge
    Aspect(
        "optics.emitter",
        "4 optics",
        "ZPL, Debye-Waller factor, lifetimes, ISC",
        False,
        inputs=(r"materials\[.*\]\.zero_phonon_line",),
        impact="optical readout and initialisation not derived from the emitter",
    ),
    Aspect(
        "optics.collection",
        "4 optics",
        "photon collection and detection",
        False,
        inputs=(r"operations\[.*\]\.photon_counting\..*",),
        impact="readout counts not derived from collection optics",
    ),
    Aspect(
        "optics.photoionisation",
        "4 optics",
        "photo-ionisation, laser heating",
        True,
        impact="readout and initialisation side effects ignored (optimistic)",
    ),
    # 5 initialisation
    Aspect(
        "init.error",
        "5 initialisation",
        "initialisation error",
        True,
        outputs=("op.{init_ops}.error",),
        applies=_has_ops("init_ops"),
    ),
    Aspect(
        "init.time",
        "5 initialisation",
        "initialisation time",
        False,
        outputs=("op.{init_ops}.duration",),
        applies=_has_ops("init_ops"),
    ),
    # 6 gates and control
    Aspect(
        "gate.single",
        "6 gates",
        "single-qubit gate error",
        True,
        outputs=("op.{single_ops}.error",),
    ),
    Aspect(
        "gate.local_2q",
        "6 gates",
        "in-cell two-qubit gate (e.g. electron-nuclear)",
        True,
        outputs=("op.{local_2q_ops}.error",),
        applies=_has_ops("local_2q_ops"),
    ),
    Aspect(
        "gate.link",
        "6 gates",
        "inter-cell entangling gate",
        True,
        outputs=("op.{link_op}.error",),
        applies=lambda r, c: r.link_op is not None,
    ),
    Aspect(
        "gate.control",
        "6 gates",
        "control errors (pulse imperfections)",
        True,
        inputs=(r"operations\[.*\]\.control_error",),
    ),
    Aspect("gate.leakage", "6 gates", "leakage", False, outputs=("noise.p_leak",)),
    Aspect("gate.crosstalk", "6 gates", "crosstalk", True, outputs=("noise.p_crosstalk",)),
    Aspect(
        "gate.addressing",
        "6 gates",
        "spectral addressing at scale",
        True,
        outputs=("scale.ref.selectivity_margin",),
    ),
    # 7 readout
    Aspect(
        "readout.error",
        "7 readout",
        "measurement error",
        True,
        outputs=("op.{readout_ops}.error",),
        applies=_has_ops("readout_ops"),
    ),
    Aspect(
        "readout.time",
        "7 readout",
        "measurement time",
        True,
        outputs=("op.{readout_ops}.duration",),
        applies=_has_ops("readout_ops"),
    ),
    Aspect(
        "readout.backaction",
        "7 readout",
        "readout back-action on neighbours",
        True,
        special=_readout_backaction,
        impact="dephasing of neighbours during readout ignored (optimistic)",
    ),
    # 8 couplings and interfaces
    Aspect(
        "link.strength",
        "8 couplings",
        "inter-cell coupling strength",
        True,
        outputs=("coupling.{link_coupling}.strength",),
        applies=lambda r, c: r.link_coupling is not None,
    ),
    Aspect(
        "link.geometry",
        "8 couplings",
        "inter-cell distance / layout",
        False,
        inputs=(r"couplings\[{link_coupling}\]\.distance",),
        applies=lambda r, c: r.link_coupling is not None,
    ),
    Aspect(
        "interface.swap",
        "8 couplings",
        "interface swap between platforms",
        True,
        outputs=("op.{interface_ops}.error",),
        applies=_has_ops("interface_ops"),
    ),
    # 9 QEC and logical
    Aspect(
        "qec.cell_composition",
        "9 QEC",
        "cell sequence -> per-round error rates",
        True,
        outputs=("noise.p_eff",),
        impact="",
    ),
    Aspect(
        "qec.noise_model",
        "9 QEC",
        "circuit noise -> threshold",
        True,
        outputs=("qec.circuit.threshold_scale",),
        special=_qec_law,
    ),
    Aspect(
        "qec.logical_error",
        "9 QEC",
        "logical error per round",
        True,
        outputs=("qec.logical_error_per_round",),
    ),
    Aspect(
        "qec.logical_ops",
        "9 QEC",
        "logical operations (lattice surgery, magic states)",
        False,
        impact="memory only",
    ),
    # 10 fabrication
    Aspect(
        "fab.synthesis",
        "10 fabrication",
        "synthesis / creation yield",
        False,
        inputs=(r"manufacturing\.(synthesis|creation)_yield",),
    ),
    Aspect(
        "fab.placement",
        "10 fabrication",
        "placement yield and precision",
        True,
        inputs=(r"manufacturing\.placement_yield",),
    ),
    # 11 system
    Aspect(
        "system.wiring",
        "11 system",
        "wiring and I/O at scale",
        True,
        outputs=("scale.ref.wiring_margin",),
    ),
    Aspect(
        "system.thermal",
        "11 system",
        "cooling and heat load",
        False,
        outputs=("cost.cooling_power_per_cell",),
    ),
    Aspect(
        "system.cost",
        "11 system",
        "cost per logical qubit",
        False,
        outputs=("cost.total_per_logical_qubit",),
    ),
    Aspect(
        "system.scale",
        "11 system",
        "credible path to scale",
        True,
        outputs=("scale.credible_path",),
    ),
)


@dataclass
class AspectResult:
    aspect: Aspect
    status: Status
    value: str = ""
    source: str = ""
    keys: list[str] = field(default_factory=list)


def _classify(est: Estimate, is_output: bool) -> Status:
    src = est.provenance.source_type
    if src in (SourceType.BOUND, SourceType.REQUIREMENT):
        return Status.MISSING  # a strict evaluation's stand-in for an unknown value
    if est.contains_toy:
        return Status.TOY
    if src in (SourceType.EXPERIMENT, SourceType.LITERATURE, SourceType.PHYSICAL_CONSTANT):
        return Status.SOURCED
    if src is SourceType.DESIGN_CHOICE:
        return Status.DESIGN
    if src in (SourceType.HEURISTIC, SourceType.EXPERT_ESTIMATE):
        return Status.HEURISTIC
    if src is SourceType.TOY:
        return Status.TOY
    return Status.COMPUTED  # derived, simulation, surrogate


_RANK = {
    Status.TOY: 0,
    Status.MISSING: 1,  # inputs only: a strict evaluation's bound or requirement value
    Status.HEURISTIC: 2,
    Status.COMPUTED: 3,
    Status.DESIGN: 4,
    Status.SOURCED: 5,
}


def _fmt(est: Estimate, is_output: bool) -> str:
    value = est.statistic("median") if is_output else est.value
    if value is None or (isinstance(value, float) and not math.isfinite(value)):
        return "-"
    return f"{value:.4g} {est.unit}".strip()


def _expand(template: str, roles: Roles, *, regex: bool) -> list[str]:
    """Templates with role placeholders, one per role value (escaped inside regexes)."""
    out = [template]
    for name in re.findall(r"\{(\w+)\}", template):
        value = getattr(roles, name)
        values = value if isinstance(value, tuple) else (value,)
        out = [
            t.replace("{" + name + "}", re.escape(v) if regex else v)
            for t in out
            for v in values
            if v is not None
        ]
    return out


def toy_origins(
    key: str, evaluation: Any, inputs: dict[str, Estimate], memo: dict[str, list[str]] | None = None
) -> list[str]:
    """Inputs (candidate paths) or TOY rules (stage names) that make ``key`` toy."""
    memo = {} if memo is None else memo
    if key in memo:
        return memo[key]
    memo[key] = []  # guards against cycles
    est = evaluation.outputs.get(key)
    if est is None:
        given = inputs.get(key)
        found = [key] if given is not None and given.contains_toy else []
    elif not est.contains_toy:
        found = []
    else:
        found = []
        for source in est.provenance.derived_from:
            found += toy_origins(source, evaluation, inputs, memo)
        if not found:
            found = [f"TOY rule in {est.provenance.simulator or 'a pipeline stage'}"]
    memo[key] = list(dict.fromkeys(found))
    return memo[key]


def leaf_status(
    key: str, evaluation: Any, inputs: dict[str, Estimate], memo: dict[str, Status] | None = None
) -> Status:
    """Weakest class among the candidate inputs an output was computed from: an output
    built on a heuristic input is HEURISTIC, otherwise COMPUTED (TOY if tainted)."""
    memo = {} if memo is None else memo
    if key in memo:
        return memo[key]
    memo[key] = Status.COMPUTED  # guards against cycles
    est = evaluation.outputs.get(key)
    if est is None:
        given = inputs.get(key)
        status = Status.COMPUTED if given is None else _classify(given, False)
    elif est.contains_toy:
        status = Status.TOY
    else:
        status = Status.COMPUTED
        for source in est.provenance.derived_from:
            leaf = leaf_status(source, evaluation, inputs, memo)
            weak = (Status.TOY, Status.MISSING, Status.HEURISTIC)
            if leaf in weak and _RANK[leaf] < _RANK[status]:
                status = leaf
    memo[key] = status
    return status


def assess(candidate: Any, evaluation: Any) -> list[AspectResult]:
    """Status of every registered aspect for one design and its evaluation."""
    roles = Roles.of(candidate)
    inputs = dict(candidate.iter_estimates())
    results = []
    for aspect in REGISTRY:
        if aspect.applies is not None and not aspect.applies(roles, candidate):
            results.append(AspectResult(aspect, Status.NA))
            continue
        if aspect.special is not None:
            special = aspect.special(candidate, evaluation, roles)
            if special is not None:
                status, value, source = special
                results.append(AspectResult(aspect, status, value, source))
                continue
            if not aspect.outputs and not aspect.inputs:
                results.append(AspectResult(aspect, Status.MISSING, "", aspect.impact))
                continue
        found: list[tuple[str, Estimate, bool]] = []
        for template in aspect.outputs:
            for key in _expand(template, roles, regex=False):
                est = evaluation.outputs.get(key)
                if est is not None:
                    found.append((key, est, True))
        for template in aspect.inputs:
            for pattern in _expand(template, roles, regex=True):
                rx = re.compile(pattern + r"$")
                found += [(p, e, False) for p, e in inputs.items() if rx.match(p)]
        if not found:
            note = aspect.impact or "no value for this design"
            results.append(AspectResult(aspect, Status.MISSING, "", note))
            continue
        statuses = [
            leaf_status(k, evaluation, inputs) if out else _classify(est, out)
            for k, est, out in found
        ]
        worst = min(statuses, key=lambda s: _RANK[s])
        key, est, is_output = found[statuses.index(worst)]
        source = (
            est.provenance.reference or est.provenance.notes or est.provenance.source_type.value
        )
        if worst is Status.TOY:
            origins = list(dict.fromkeys(toy_origins(key, evaluation, inputs))) if is_output else []
            if origins:
                more = f" (+{len(origins) - 3} more)" if len(origins) > 3 else ""
                source = "toy: " + ", ".join(origins[:3]) + more
        elif is_output and worst is Status.MISSING:
            source = "computed; rests on a bound or requirement for an unknown input"
        elif is_output and worst is Status.HEURISTIC:
            source = "computed; rests on a heuristic input"
        elif is_output:
            fidelity = int(est.fidelity)
            source = "computed from non-toy inputs" + (
                f", fidelity F{fidelity}" if fidelity else ""
            )
        results.append(
            AspectResult(
                aspect, worst, _fmt(est, is_output), source[:140], [k for k, _, _ in found]
            )
        )
    return results


@dataclass(frozen=True)
class Score:
    critical: int
    good: int
    toy: int
    missing: int

    @property
    def fraction(self) -> float:
        return self.good / self.critical if self.critical else float("nan")

    @property
    def end_to_end(self) -> bool:
        return self.critical > 0 and self.toy == 0 and self.missing == 0


def score(results: Sequence[AspectResult]) -> Score:
    crit = [r for r in results if r.aspect.critical and r.status is not Status.NA]
    return Score(
        critical=len(crit),
        good=sum(r.status in GOOD for r in crit),
        toy=sum(r.status is Status.TOY for r in crit),
        missing=sum(r.status is Status.MISSING for r in crit),
    )


def to_dict(candidate: Any, results: Sequence[AspectResult]) -> dict[str, Any]:
    """The dossier as data (``dossiers/NN.json`` of a campaign, read by the UI)."""
    s = score(results)
    return {
        "name": candidate.name,
        "score": {**asdict(s), "fraction": s.fraction, "end_to_end": s.end_to_end},
        "aspects": [
            {
                "id": r.aspect.id,
                "layer": r.aspect.layer,
                "title": r.aspect.title,
                "critical": r.aspect.critical,
                "status": r.status.value,
                "value": r.value,
                "source": r.source,
                "impact": r.aspect.impact,
            }
            for r in results
        ],
    }


def render(candidate: Any, evaluation: Any, results: Sequence[AspectResult]) -> str:
    s = score(results)
    lines = [
        f"# Dossier: {candidate.name}",
        "",
        f"End-to-end score: {s.good}/{s.critical} critical aspects sourced, computed or design "
        f"({100 * s.fraction:.0f} %); {s.toy} toy, {s.missing} missing."
        + (" End-to-end: yes." if s.end_to_end else " End-to-end: no."),
        "",
    ]
    layer = None
    for r in results:
        if r.aspect.layer != layer:
            layer = r.aspect.layer
            lines += [
                "",
                f"## {layer}",
                "",
                "| aspect | critical | status | value | source / note |",
                "|---|---|---|---|---|",
            ]
        lines.append(
            f"| {r.aspect.title} | {'yes' if r.aspect.critical else ''} | {r.status.value} "
            f"| {r.value} | {r.source} |"
        )
    weak = [r for r in results if r.aspect.critical and r.status in (Status.TOY, Status.MISSING)]
    if weak:
        lines += ["", "## Critical gaps", ""]
        lines += [
            f"- {r.aspect.title} ({r.status.value}): {r.source or r.aspect.impact}" for r in weak
        ]
    return "\n".join(lines) + "\n"
