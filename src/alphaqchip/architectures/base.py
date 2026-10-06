"""Architecture builders: parameters (genotype) -> Candidate (phenotype).

An architecture config file (``configs/architecture/<family>/<name>.yaml``)
names a registered builder and gives its parameters. Numbers in parameters are
Estimates (shorthand allowed) whose default provenance comes from the file's
``provenance`` block - TOY for all seed files shipped with this repository.

Search variables address parameters by dotted path; :func:`apply_overrides`
sets them on the explicit (validated, dumped) parameter tree, so shorthand
strings never need to be edited in place.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import (
    ArchitectureFamily,
    CouplingMechanism,
    DemonstrationStatus,
    InitializationMechanism,
    OperationKind,
    ReadoutMechanism,
)
from alphaqchip.core.estimate import (
    DimensionlessEstimate,
    Estimate,
    FrequencyEstimate,
    GyromagneticEstimate,
    LengthEstimate,
    MagneticFieldEstimate,
    ProbabilityEstimate,
    TemperatureEstimate,
    TimeEstimate,
    estimate_context,
)
from alphaqchip.core.models import (
    Candidate,
    CoherenceProperties,
    CostInputs,
    Coupling,
    ErrorBudgetInputs,
    IntegrationSpec,
    ManufacturingSpec,
    OperatingConditions,
    Operation,
    PhotonCountingReadout,
    QECSpec,
    ScalingSpec,
    SpinProperties,
)
from alphaqchip.core.provenance import Provenance
from alphaqchip.core.registry import Registry
from alphaqchip.core.units import convert_scalar, validate_unit


class _Params(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


# ------------------------------------------------------------------ configs
class ArchitectureConfig(BaseModel):
    """Contents of one ``configs/architecture/**.yaml`` file."""

    model_config = ConfigDict(extra="forbid")

    name: str
    builder: str
    description: str = ""
    provenance: dict[str, Any] = Field(
        default_factory=lambda: {"source_type": "toy", "notes": "synthetic placeholder value"}
    )
    params: dict[str, Any] = Field(default_factory=dict)
    tags: list[str] = Field(default_factory=list)

    def default_provenance(self) -> Provenance:
        return Provenance.model_validate(self.provenance)


# ------------------------------------------------------------ shared blocks
class SpinBlock(_Params):
    spin: float | None = Field(default=None, description="None: filled from isotope table (nuclei)")
    g_iso: DimensionlessEstimate | None = None
    gyromagnetic_ratio: GyromagneticEstimate | None = None
    zfs_D: FrequencyEstimate | None = None
    zfs_E: FrequencyEstimate | None = None
    clock_transition_frequency: FrequencyEstimate | None = None
    coherence: CoherenceProperties = CoherenceProperties()
    max_operating_temperature: TemperatureEstimate | None = None

    def spin_properties(
        self, spin: float | None = None, gamma: Estimate | None = None
    ) -> SpinProperties:
        value = self.spin if self.spin is not None else spin
        if value is None:
            raise ValueError("spin quantum number unknown: give 'spin' or use a tabulated isotope")
        return SpinProperties(
            spin=value,
            g_iso=self.g_iso,
            gyromagnetic_ratio=self.gyromagnetic_ratio or gamma,
            zfs_D=self.zfs_D,
            zfs_E=self.zfs_E,
            clock_transition_frequency=self.clock_transition_frequency,
        )


class DriveBlock(_Params):
    mechanism: str = "microwave"
    rabi_frequency: FrequencyEstimate | None = None
    duration: TimeEstimate | None = None
    error: ProbabilityEstimate | None = None
    control_error: ProbabilityEstimate | None = None
    demonstration: DemonstrationStatus = DemonstrationStatus.HYPOTHETICAL


class InitBlock(_Params):
    mechanism: InitializationMechanism
    duration: TimeEstimate | None = None
    error: ProbabilityEstimate | None = None
    control_error: ProbabilityEstimate | None = None
    demonstration: DemonstrationStatus = DemonstrationStatus.HYPOTHETICAL


class ReadoutBlock(_Params):
    mechanism: ReadoutMechanism
    single_shot: bool
    qnd: bool
    duration: TimeEstimate | None = None
    error: ProbabilityEstimate | None = None
    control_error: ProbabilityEstimate | None = None
    photon_counting: PhotonCountingReadout | None = None
    demonstration: DemonstrationStatus = DemonstrationStatus.HYPOTHETICAL


class LinkBlock(_Params):
    """Coupling used for the entangling gate between neighbouring cells (or within a cell)."""

    mechanism: CouplingMechanism
    distance: LengthEstimate | None = None
    angle_to_field_deg: float | None = Field(default=None, ge=0, le=180)
    strength: FrequencyEstimate | None = None
    attempt_rate: FrequencyEstimate | None = None
    success_probability: ProbabilityEstimate | None = None
    link_fidelity: ProbabilityEstimate | None = None
    duration: TimeEstimate | None = None
    error: ProbabilityEstimate | None = None
    control_error: ProbabilityEstimate | None = None
    crosstalk: ProbabilityEstimate | None = None
    leakage: ProbabilityEstimate | None = None
    erasure_fraction: ProbabilityEstimate | None = None
    demonstration: DemonstrationStatus = DemonstrationStatus.HYPOTHETICAL


class CommonParams(_Params):
    """Parameters every builder accepts."""

    temperature: TemperatureEstimate
    magnetic_field: MagneticFieldEstimate
    environment: str = "unspecified"
    integration: IntegrationSpec = IntegrationSpec()
    manufacturing: ManufacturingSpec = ManufacturingSpec()
    cost_inputs: CostInputs = CostInputs()
    error_budget: ErrorBudgetInputs = ErrorBudgetInputs()
    qec: QECSpec = QECSpec()
    scaling: ScalingSpec = ScalingSpec()

    def conditions(self) -> OperatingConditions:
        return OperatingConditions(
            temperature=self.temperature,
            magnetic_field=self.magnetic_field,
            environment=self.environment,
        )


# --------------------------------------------------------- element helpers
def coupling_from_link(
    coupling_id: str, source: str, target: str, link: LinkBlock, *, intercell: bool
) -> Coupling:
    return Coupling(
        id=coupling_id,
        source=source,
        target=target,
        mechanism=link.mechanism,
        intercell=intercell,
        strength=link.strength,
        distance=link.distance,
        angle_to_field_deg=link.angle_to_field_deg,
        attempt_rate=link.attempt_rate,
        success_probability=link.success_probability,
        link_fidelity=link.link_fidelity,
    )


def two_qubit_op(
    name: str,
    targets: tuple[str, str],
    coupling_id: str,
    link: LinkBlock,
    *,
    intercell: bool,
    mechanism: str = "",
) -> Operation:
    kind = (
        OperationKind.HERALDED_ENTANGLEMENT
        if link.mechanism is CouplingMechanism.OPTICAL
        else OperationKind.GATE_2Q
    )
    return Operation(
        name=name,
        kind=kind,
        targets=targets,
        intercell=intercell,
        coupling=coupling_id,
        mechanism=mechanism or link.mechanism.value,
        duration=link.duration,
        error=link.error,
        control_error=link.control_error,
        crosstalk=link.crosstalk,
        leakage=link.leakage,
        erasure_fraction=link.erasure_fraction,
        demonstration=link.demonstration,
    )


def drive_op(name: str, target: str, drive: DriveBlock) -> Operation:
    return Operation(
        name=name,
        kind=OperationKind.GATE_1Q,
        targets=(target,),
        mechanism=drive.mechanism,
        rabi_frequency=drive.rabi_frequency,
        duration=drive.duration,
        error=drive.error,
        control_error=drive.control_error,
        demonstration=drive.demonstration,
    )


def init_op(
    name: str, target: str, init: InitBlock, source_operations: Sequence[str] = ()
) -> Operation:
    return Operation(
        name=name,
        kind=OperationKind.INITIALIZATION,
        targets=(target,),
        mechanism=init.mechanism.value,
        initialization=init.mechanism,
        duration=init.duration,
        error=init.error,
        control_error=init.control_error,
        source_operations=tuple(source_operations),
        demonstration=init.demonstration,
    )


def readout_op(name: str, target: str, readout: ReadoutBlock) -> Operation:
    return Operation(
        name=name,
        kind=OperationKind.READOUT,
        targets=(target,),
        mechanism=readout.mechanism.value,
        readout=readout.mechanism,
        single_shot=readout.single_shot,
        qnd=readout.qnd,
        duration=readout.duration,
        error=readout.error,
        control_error=readout.control_error,
        photon_counting=readout.photon_counting,
        demonstration=readout.demonstration,
    )


# ----------------------------------------------------------------- builders
@dataclass(frozen=True)
class BuildInfo:
    name: str
    description: str = ""
    tags: tuple[str, ...] = ()
    parents: tuple[str, ...] = ()
    config_params: dict[str, Any] = field(default_factory=dict)


BuildFunction = Callable[[Any, BuildInfo], Candidate]


@dataclass(frozen=True)
class Builder:
    name: str
    family: ArchitectureFamily
    params_model: type[BaseModel]
    build: BuildFunction
    description: str


BUILDERS: Registry[Builder] = Registry("architecture builder")


def register_builder(
    name: str, family: ArchitectureFamily, params_model: type[BaseModel], description: str
) -> Callable[[BuildFunction], BuildFunction]:
    def decorator(func: BuildFunction) -> BuildFunction:
        BUILDERS.add(name, Builder(name, family, params_model, func, description))
        return func

    return decorator


def validate_params(config: ArchitectureConfig) -> BaseModel:
    builder = BUILDERS.get(config.builder)
    return builder.params_model.model_validate(
        config.params, context=estimate_context(config.default_provenance())
    )


@dataclass(frozen=True)
class PreparedParams:
    """Validated parameters of a config, computed once (searches build many candidates
    from one config)."""

    params: BaseModel


def prepare_params(config: ArchitectureConfig) -> PreparedParams:
    return PreparedParams(validate_params(config))


def build_candidate(
    config: ArchitectureConfig,
    *,
    overrides: Mapping[str, Any] | None = None,
    temperature: Estimate | None = None,
    parents: Sequence[str] = (),
    prepared: PreparedParams | None = None,
) -> Candidate:
    """Validate parameters, apply overrides (search variables) and build the candidate.
    ``prepared`` (from :func:`prepare_params` for this config) skips re-validation."""
    builder = BUILDERS.get(config.builder)
    if prepared is None:
        prepared = prepare_params(config)
    params = prepared.params
    if overrides:
        params = apply_overrides(params, overrides, config.default_provenance())
    if temperature is not None:
        params = params.model_copy(update={"temperature": temperature})
    info = BuildInfo(
        name=config.name,
        description=config.description,
        tags=tuple(config.tags),
        parents=tuple(parents),
        config_params=params.model_dump(mode="json"),
    )
    return builder.build(params, info)


# ---------------------------------------------------------------- overrides
_ESTIMATE_KEYS = {"value", "unit", "uncertainty", "provenance"}


def _is_estimate_dict(node: Any) -> bool:
    return isinstance(node, dict) and set(node) >= _ESTIMATE_KEYS


@dataclass(frozen=True)
class Override:
    """A value for a parameter path; ``unit`` applies when the target is an Estimate."""

    value: Any
    unit: str | None = None
    mode: Literal["design_choice", "keep_provenance"] = "design_choice"


def set_path(tree: dict[str, Any], path: str, override: Override) -> None:
    parts = path.split(".")
    node: Any = tree
    for part in parts[:-1]:
        if not isinstance(node, dict) or part not in node or node[part] is None:
            raise KeyError(f"parameter path {path!r}: {part!r} not found")
        node = node[part]
    leaf = parts[-1]
    if not isinstance(node, dict) or leaf not in node:
        raise KeyError(f"parameter path {path!r}: {leaf!r} not found")
    target = node[leaf]
    if _is_estimate_dict(target):
        value = float(override.value)
        if override.unit is not None:
            value = convert_scalar(value, validate_unit(override.unit), target["unit"])
        target = dict(target)
        target["value"] = value
        unc = dict(target["uncertainty"])
        if unc.get("kind") == "uniform":
            unc["low"], unc["high"] = min(unc["low"], value), max(unc["high"], value)
        if unc.get("kind") == "empirical":
            unc = {"kind": "unknown"}
        target["uncertainty"] = unc
        if override.mode == "design_choice":
            target["provenance"] = Provenance.design("value chosen by search/override").model_dump(
                mode="json"
            )
        node[leaf] = target
    else:
        node[leaf] = override.value


def _shallow(node: Any) -> Any:
    """One level of a model (its field values) or a dict, as a new dict."""
    if isinstance(node, BaseModel):
        return {name: getattr(node, name) for name in type(node).model_fields}
    if isinstance(node, dict):
        return dict(node)
    return node


def _open_path(tree: dict[str, Any], path: str) -> None:
    """Turn the models along ``path`` into dicts (copy-on-write) and the leaf estimate into
    its JSON form, so :func:`set_path` can edit it; everything off the path is shared."""
    parts = path.split(".")
    node = tree
    for part in parts[:-1]:
        child = node.get(part)
        if not isinstance(child, BaseModel | dict):
            return  # set_path reports the missing path
        node[part] = node = _shallow(child)
    if isinstance(node.get(parts[-1]), Estimate):
        node[parts[-1]] = node[parts[-1]].model_dump(mode="json")


def apply_overrides(
    params: BaseModel, overrides: Mapping[str, Any], provenance: Provenance
) -> BaseModel:
    """Parameters with values replaced at dotted paths, re-validated along those paths.

    Sub-models off the override paths are reused as they are (they are immutable and
    were validated before); every model on a path is validated again, including the
    top level, so cross-field checks see the new values.
    """
    tree = _shallow(params)
    for path, raw in overrides.items():
        _open_path(tree, path)
        set_path(tree, path, raw if isinstance(raw, Override) else Override(raw))
    return type(params).model_validate(tree, context=estimate_context(provenance))


def nuclear_constant(value_hz_per_t: float, reference: str) -> Estimate:
    """Gyromagnetic ratio from the isotope table as an exact physical constant."""
    from alphaqchip.core.uncertainty import ExactUncertainty

    return Estimate(
        value=value_hz_per_t,
        unit="Hz/T",
        uncertainty=ExactUncertainty(source="tabulated nuclear constant"),
        provenance=Provenance.constant(reference),
    )


__all__ = [
    "BUILDERS",
    "ArchitectureConfig",
    "BuildInfo",
    "Builder",
    "CommonParams",
    "DriveBlock",
    "InitBlock",
    "LinkBlock",
    "Override",
    "PreparedParams",
    "ReadoutBlock",
    "SpinBlock",
    "apply_overrides",
    "build_candidate",
    "coupling_from_link",
    "drive_op",
    "init_op",
    "nuclear_constant",
    "prepare_params",
    "readout_op",
    "register_builder",
    "two_qubit_op",
    "validate_params",
]
