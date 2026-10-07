"""Canonical candidate model: a physical architecture as a typed graph.

A :class:`Candidate` describes one **unit cell** of an architecture:

* ``materials``  - what things are made of (molecules, hosts, defects, optics, electronics)
* ``components`` - graph nodes: spins, emitters, detectors, couplers ...
* ``couplings``  - graph edges: hyperfine, dipolar, exchange, optical links ...
  (``intercell=True`` edges connect a component to its counterpart in a
  neighbouring cell; tiling the cell gives the chip-level graph)
* ``operations`` - physical primitives: gates, initialisation, readout
* ``cell``       - how the primitives realise the abstract qubit used by QEC
* integration / manufacturing / cost inputs / QEC settings
* ``scaling``    - how cells are addressed, tiled, grouped into modules and
  linked when the architecture grows to many logical qubits (docs/scalability.md)

Everything numerical is an :class:`~alphaqchip.core.estimate.Estimate`.
Evaluation *outputs* (gate errors, logical error rates, costs) are not stored
here; they live in :class:`alphaqchip.evaluation.interfaces.CandidateEvaluation`.
The mapping from the original flat field list to this structure is documented
in ``docs/candidate_schema.md``.
"""

from __future__ import annotations

from collections.abc import Iterator
from typing import Annotated, Any, Literal

from pydantic import BaseModel, ConfigDict, Field, StringConstraints, model_validator

from alphaqchip.candidates import MaterialSpec
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    ControlScheme,
    CouplingMechanism,
    CrosstalkRange,
    DegreeOfFreedom,
    DemonstrationStatus,
    InitializationMechanism,
    InterconnectKind,
    OperationKind,
    QECCodeFamily,
    ReadoutMechanism,
    ReadoutScheme,
)
from alphaqchip.core.estimate import (
    AreaEstimate,
    CostEstimate,
    DimensionlessEstimate,
    ElectricFieldEstimate,
    EnergyEstimate,
    Estimate,
    FrequencyEstimate,
    GyromagneticEstimate,
    LengthEstimate,
    MagneticFieldEstimate,
    PowerEstimate,
    PressureEstimate,
    ProbabilityEstimate,
    TemperatureEstimate,
    TimeEstimate,
)
from alphaqchip.core.provenance import stable_hash
from alphaqchip.core.units import require_dimension

Identifier = Annotated[str, StringConstraints(pattern=r"^[A-Za-z][A-Za-z0-9_.\-]*$", max_length=64)]


class _Frozen(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


# --------------------------------------------------------------------- tensors
class TensorSpec(_Frozen):
    """Rank-2 interaction tensor by principal values and ZYZ Euler angles (degrees)."""

    principal_values: tuple[Estimate, Estimate, Estimate]
    euler_zyz_deg: tuple[float, float, float] = (0.0, 0.0, 0.0)

    @model_validator(mode="after")
    def _same_dimension(self) -> TensorSpec:
        first = self.principal_values[0].unit
        for value in self.principal_values[1:]:
            require_dimension(value.unit, first, "tensor principal value")
        return self

    @classmethod
    def isotropic(cls, value: Estimate) -> TensorSpec:
        return cls(principal_values=(value, value, value))

    @property
    def unit(self) -> str:
        return self.principal_values[0].unit

    def isotropic_value(self, unit: str | None = None) -> float:
        return sum(v.magnitude(unit) for v in self.principal_values) / 3.0


# ----------------------------------------------------------- spin & coherence
class SpinProperties(_Frozen):
    """Spin-Hamiltonian parameters of one spin-bearing component (H/h in Hz)."""

    spin: float = Field(gt=0, description="S for electrons, I for nuclei (multiple of 1/2).")
    g_iso: DimensionlessEstimate | None = None
    g_tensor: TensorSpec | None = None
    gyromagnetic_ratio: GyromagneticEstimate | None = Field(
        default=None, description="gamma/(2 pi) in Hz/T, sign preserved (nuclei)."
    )
    zfs_D: FrequencyEstimate | None = None
    zfs_E: FrequencyEstimate | None = None
    clock_transition_frequency: FrequencyEstimate | None = None
    qubit_subspace: str | None = Field(default=None, description="e.g. 'mS=-1/2 <-> +1/2'")

    @model_validator(mode="after")
    def _check(self) -> SpinProperties:
        if abs(2 * self.spin - round(2 * self.spin)) > 1e-9:
            raise ValueError(f"spin must be a multiple of 1/2, got {self.spin}")
        if self.spin < 1 and (self.zfs_D is not None or self.zfs_E is not None):
            raise ValueError("zero-field splitting requires spin >= 1")
        if self.g_iso is None and self.g_tensor is None and self.gyromagnetic_ratio is None:
            raise ValueError("spin needs g_iso, g_tensor or gyromagnetic_ratio for the Zeeman term")
        return self


class SpinBathSensitivity(_Frozen):
    """How Hahn-echo T2 scales with one nuclear-spin isotope fraction.

    Gamma2(c) = Gamma2_ref * [(1 - f) + f * (c / c_ref) ** exponent]
    with ``f = bath_limited_fraction``: the share of the decoherence rate at the
    reference fraction that the nuclear bath causes. TOY unless ``f`` and the
    exponent come from a bath calculation: f = T2(measured) / T2(bath) and the
    exponent from bath-limited T2 at several fractions, both from cluster-correlation
    expansion (``alphaqchip.spin.cce``, ``scripts/cce_t2.py``); then set
    ``exponent_source``.
    """

    element: str
    mass_number: int
    reference_fraction: float = Field(gt=0.0, le=1.0)
    bath_limited_fraction: ProbabilityEstimate
    exponent: float = Field(default=1.0, gt=0)
    exponent_source: str | None = Field(
        default=None, description="computation the exponent comes from; null: TOY default"
    )
    material: str | None = Field(
        default=None, description="Material whose isotope fraction drives the bath (default: own)."
    )


class TemperatureScaling(_Frozen):
    """T1 at the operating temperature from T1 at the reference temperature.

    ``power_law`` (TOY/phenomenological): T1 ∝ T^-n.
    ``orbach``: 1/T1 ∝ 1/(exp(Delta/kT) - 1), a two-phonon Orbach process through an
    excited level at the measured energy ``orbach_gap`` (``spin.coherence.t1_orbach``).
    ``T2_tracks_T1``: T2 scales with T1 (measured, e.g. T2 ≈ 2/3 T1 for N@C60).
    """

    process: Literal["power_law", "orbach"] = "power_law"
    T1_exponent: DimensionlessEstimate | None = None
    orbach_gap: EnergyEstimate | None = None
    T2_tracks_T1: bool = False

    @model_validator(mode="after")
    def _parameters(self) -> TemperatureScaling:
        if self.process == "power_law" and self.T1_exponent is None:
            raise ValueError("power_law temperature scaling needs T1_exponent")
        if self.process == "orbach" and self.orbach_gap is None:
            raise ValueError("orbach temperature scaling needs orbach_gap (energy)")
        return self


class CoherenceProperties(_Frozen):
    reference_temperature: TemperatureEstimate | None = None
    T1: TimeEstimate | None = None
    T2_star: TimeEstimate | None = None
    T2_hahn: TimeEstimate | None = None
    T2_DD: TimeEstimate | None = None
    T1rho: TimeEstimate | None = None
    bath: SpinBathSensitivity | None = None
    temperature_scaling: TemperatureScaling | None = None
    T2_intrinsic: bool = Field(
        default=False,
        description="the T2 values are intrinsic (pure-dephasing) times, measured where T1 was "
        "much longer: the T1 rate is added at operating conditions, 1/T2 = 1/T2_i + 1/(2 T1), "
        "and the declared T2 <= 2 T1 check does not apply to them",
    )


# ------------------------------------------------------------------ graph nodes
class Component(_Frozen):
    id: Identifier
    role: ComponentRole
    dof: DegreeOfFreedom
    label: str = ""
    material: str = Field(description="Key into Candidate.materials.")
    spin: SpinProperties | None = None
    coherence: CoherenceProperties | None = None
    max_operating_temperature: TemperatureEstimate | None = Field(
        default=None, description="Above this temperature the component does not function."
    )
    thermal_stage: TemperatureEstimate | None = Field(
        default=None,
        description="Fixed stage temperature (e.g. SNSPD at 2.5 K). None: scenario temperature.",
    )
    tags: tuple[str, ...] = ()


class Coupling(_Frozen):
    id: Identifier
    source: str
    target: str
    mechanism: CouplingMechanism
    intercell: bool = Field(
        default=False, description="source in this cell, target in a neighbouring cell"
    )
    strength: FrequencyEstimate | None = Field(
        default=None, description="Secular coupling constant (J, A_iso) in Hz."
    )
    tensor: TensorSpec | None = None
    distance: LengthEstimate | None = None
    angle_to_field_deg: float | None = Field(default=None, ge=0.0, le=180.0)
    success_probability: ProbabilityEstimate | None = None
    attempt_rate: FrequencyEstimate | None = None
    link_fidelity: ProbabilityEstimate | None = None
    used_for_gates: bool = True
    notes: str | None = None

    @model_validator(mode="after")
    def _check(self) -> Coupling:
        mech = self.mechanism
        if (
            mech is CouplingMechanism.MAGNETIC_DIPOLAR
            and self.strength is None
            and self.distance is None
        ):
            raise ValueError(f"dipolar coupling {self.id!r} needs 'strength' or 'distance'")
        if (
            mech is CouplingMechanism.OPTICAL
            and self.strength is None
            and (self.attempt_rate is None or self.success_probability is None)
        ):
            raise ValueError(f"optical link {self.id!r} needs attempt_rate and success_probability")
        return self


class PhotonCountingReadout(_Frozen):
    """Readout by thresholding photon counts (Poisson statistics)."""

    mean_counts_bright: DimensionlessEstimate
    mean_counts_dark: DimensionlessEstimate
    repetitions: int = Field(default=1, ge=1)
    time_per_repetition: TimeEstimate


class Operation(_Frozen):
    """A physical primitive. Missing durations/errors are derived by evaluators."""

    name: Identifier
    kind: OperationKind
    targets: tuple[str, ...]
    intercell: bool = Field(default=False, description="second target lives in a neighbouring cell")
    mechanism: str = ""
    coupling: str | None = None
    rabi_frequency: FrequencyEstimate | None = None
    duration: TimeEstimate | None = None
    error: ProbabilityEstimate | None = Field(
        default=None,
        description="Average gate infidelity / preparation error / assignment error.",
    )
    control_error: ProbabilityEstimate | None = Field(
        default=None, description="Additional control-imperfection floor (added to derived error)."
    )
    leakage: ProbabilityEstimate | None = None
    crosstalk: ProbabilityEstimate | None = None
    erasure_fraction: ProbabilityEstimate | None = Field(
        default=None, description="Fraction of the error that is heralded (erasure)."
    )
    initialization: InitializationMechanism | None = None
    readout: ReadoutMechanism | None = None
    single_shot: bool | None = None
    qnd: bool | None = None
    photon_counting: PhotonCountingReadout | None = None
    source_operations: tuple[str, ...] = Field(
        default=(), description="Ops whose errors compose into this one (e.g. spin-transfer init)."
    )
    demonstration: DemonstrationStatus = DemonstrationStatus.HYPOTHETICAL
    notes: str | None = None

    @model_validator(mode="after")
    def _check(self) -> Operation:
        k = self.kind
        n = len(self.targets)
        if k is OperationKind.GATE_1Q and n != 1:
            raise ValueError(f"{self.name}: single-qubit gate needs exactly one target")
        if k in {OperationKind.GATE_2Q, OperationKind.HERALDED_ENTANGLEMENT}:
            if n != 2:
                raise ValueError(f"{self.name}: two-qubit operation needs exactly two targets")
            if self.coupling is None:
                raise ValueError(f"{self.name}: two-qubit operation must name the coupling it uses")
        if k is OperationKind.INITIALIZATION and (self.initialization is None or n != 1):
            raise ValueError(f"{self.name}: initialisation needs a mechanism and one target")
        if k is OperationKind.READOUT:
            if self.readout is None or n != 1:
                raise ValueError(f"{self.name}: readout needs a mechanism and one target")
            if self.single_shot is None or self.qnd is None:
                raise ValueError(f"{self.name}: readout must declare single_shot and qnd")
        return self


class QuantumCell(_Frozen):
    """Maps the physical graph onto the abstract qubit seen by the QEC layer.

    Each field is an ordered sequence of operation names; errors compose and
    durations add (toy composition rule, see docs/physics_contracts.md).
    """

    data_component: str
    ancilla_component: str | None = None
    single_qubit_gate: tuple[str, ...]
    two_qubit_gate: tuple[str, ...] = Field(
        description="Entangling gate between neighbouring cells as used in syndrome extraction."
    )
    measurement: tuple[str, ...]
    reset: tuple[str, ...]
    notes: str | None = None

    @model_validator(mode="after")
    def _non_empty(self) -> QuantumCell:
        for field in ("single_qubit_gate", "two_qubit_gate", "measurement", "reset"):
            if not getattr(self, field):
                raise ValueError(f"cell.{field} must list at least one operation")
        return self

    def operation_names(self) -> set[str]:
        return {*self.single_qubit_gate, *self.two_qubit_gate, *self.measurement, *self.reset}


# ------------------------------------------------------- conditions & budgets
class OperatingConditions(_Frozen):
    temperature: TemperatureEstimate = Field(description="Scenario temperature at the qubit stage.")
    magnetic_field: MagneticFieldEstimate
    electric_field: ElectricFieldEstimate | None = None
    pressure: PressureEstimate | None = None
    environment: str = "unspecified"


class IntegrationSpec(_Frozen):
    lattice: Literal["square", "linear", "modular", "unspecified"] = "square"
    cell_pitch: LengthEstimate | None = None
    footprint_per_cell: AreaEstimate | None = None
    connectivity: int | None = Field(default=None, ge=1)
    wiring: str | None = None
    requires_optical_access: bool = False
    requires_microwave_delivery: bool = False
    notes: str | None = None


class ManufacturingSpec(_Frozen):
    synthesis_yield: ProbabilityEstimate | None = None
    placement_yield: ProbabilityEstimate | None = None
    device_yield: ProbabilityEstimate | None = None
    process_steps: int | None = Field(default=None, ge=0)
    process_complexity: DimensionlessEstimate | None = Field(
        default=None, description="TOY score; no validated complexity metric exists yet."
    )
    deterministic_placement: DemonstrationStatus | None = None
    placement_precision: LengthEstimate | None = Field(
        default=None,
        description="1-sigma placement error. If set, placement yield follows a Gaussian model "
        "erf(tolerance * pitch / (sqrt(2) sigma)) instead of placement_yield.",
    )
    placement_tolerance_fraction: float = Field(default=0.1, gt=0, le=1)
    notes: str | None = None


class CostInputs(_Frozen):
    material_cost_per_cell: CostEstimate | None = None
    fabrication_cost_per_cell: CostEstimate | None = None
    control_cost_per_cell: CostEstimate | None = None
    fixed_infrastructure_cost: CostEstimate | None = Field(
        default=None, description="Per system, excluding cooling (cooling comes from cost config)."
    )
    control_power_per_cell: PowerEstimate | None = None
    fixed_power: PowerEstimate | None = None
    heat_load_per_cell: PowerEstimate | None = Field(
        default=None, description="Heat load on the coldest stage per cell."
    )
    notes: str | None = None


class ErrorBudgetInputs(_Frozen):
    correlated_error: ProbabilityEstimate | None = Field(
        default=None, description="Per-round probability of a correlated multi-qubit error (toy)."
    )
    crosstalk: ProbabilityEstimate | None = None
    idle_error_per_round: ProbabilityEstimate | None = Field(
        default=None,
        description="Idle error per round for data carriers without T1/T2 "
        "(e.g. photon delay-line loss).",
    )
    notes: str | None = None


class QECSpec(_Frozen):
    code: QECCodeFamily = QECCodeFamily.ROTATED_SURFACE
    distance: int = Field(default=5, ge=3)

    @model_validator(mode="after")
    def _odd(self) -> QECSpec:
        if self.distance % 2 == 0:
            raise ValueError("surface-code distance must be odd")
        return self


# ------------------------------------------------------------------ scale-out
class AddressingSpec(_Frozen):
    """How control and readout reach many cells (line counts: alphaqchip.scaling.structure)."""

    control: ControlScheme = ControlScheme.INDIVIDUAL
    control_lines_per_cell: float = Field(
        default=1.0,
        gt=0,
        description="individual: lines per cell; crossbar: lines per row and per column; "
        "frequency_multiplexed: lines per group of cells; global: lines per tile",
    )
    control_multiplexing: int = Field(
        default=1, ge=1, description="frequency_multiplexed: cells sharing one control line"
    )
    readout: ReadoutScheme = ReadoutScheme.INDIVIDUAL
    readout_multiplexing: int = Field(
        default=1, ge=1, description="frequency/time multiplexed: cells per readout channel"
    )
    io_demultiplexing: int = Field(
        default=1,
        ge=1,
        description="internal lines served by one external I/O line (on-chip electronics)",
    )
    min_spatial_pitch: LengthEstimate | None = Field(
        default=None,
        description="Smallest spacing at which neighbouring cells get separate spatial "
        "channels (optical diffraction limit, electrode or via pitch). Cells closer than this "
        "share a channel and must be told apart spectrally. None: any pitch is resolvable.",
    )
    spectral_slots: DimensionlessEstimate | None = Field(
        default=None,
        description="Distinguishable frequency slots within one spatial channel "
        "(bandwidth / (linewidth x guard factor)). None: unlimited.",
    )


class CrosstalkSpec(_Frozen):
    """Range of residual (always-on or drive) crosstalk; the nearest-neighbour size is
    ``error_budget.crosstalk``."""

    range: CrosstalkRange = CrosstalkRange.NEAREST_NEIGHBOUR
    exponent: float = Field(
        default=3.0, gt=1.0, description="power_law: coupling ~ r^-exponent (dipolar: 3)"
    )
    significance: float = Field(
        default=0.01,
        gt=0,
        lt=1,
        description="pairs above this fraction of the nearest-neighbour crosstalk are calibrated",
    )


class ModuleSpec(_Frozen):
    """Tiles (cells sharing control/readout resources) and modules (dies or packages)."""

    cells_per_tile: int | None = Field(
        default=64, ge=1, description="None: a single tile spans the whole array (no reuse)"
    )
    max_cells_per_module: int | None = Field(default=None, ge=1)
    module_area: AreaEstimate | None = Field(
        default=None, description="die / module area available for cells"
    )
    io_per_module: int | None = Field(
        default=None, ge=1, description="external lines a module can take (pads, bumps, fibres)"
    )
    interconnect: InterconnectKind = InterconnectKind.NONE
    link_error: ProbabilityEstimate | None = Field(
        default=None, description="error of a two-qubit operation across a module boundary"
    )
    links_per_boundary_cell: float = Field(default=1.0, gt=0)
    line_pitch: LengthEstimate | None = Field(
        default=None,
        description="on-chip wiring pitch of line-based addressing; None: wiring escape "
        "is not modelled",
    )
    wiring_layers: int = Field(default=2, ge=1)
    reconfigurable: bool = Field(
        default=True,
        description="defective cells can be detected and mapped out (spare-cell overhead "
        "instead of losing the module)",
    )


class PartSpec(_Frozen):
    """An independently fabricated part of every cell (one platform of a heterogeneous
    architecture). Evaluation: cell yields multiply, per-cell and fixed costs and powers add,
    the manufacturing-complexity base is the largest declared one."""

    name: str
    manufacturing: ManufacturingSpec = ManufacturingSpec()
    cost_inputs: CostInputs = CostInputs()
    notes: str | None = None


class CalibrationSpec(_Frozen):
    parameters_per_cell: float = Field(default=6.0, ge=0)
    parameters_per_coupling: float = Field(default=3.0, ge=0)
    parameters_per_crosstalk_pair: float = Field(default=1.0, ge=0)


class ScalingSpec(_Frozen):
    """Scale-out architecture: physical qubit -> cell -> tile -> module -> logical qubit
    -> processor. All descriptors are inputs; evaluated by the ``toy.scaling`` stage."""

    addressing: AddressingSpec = AddressingSpec()
    crosstalk: CrosstalkSpec = CrosstalkSpec()
    module: ModuleSpec = ModuleSpec()
    calibration: CalibrationSpec = CalibrationSpec()
    notes: str | None = None


# ------------------------------------------------------------------- candidate
class Candidate(_Frozen):
    schema_version: Literal["0.1"] = "0.1"
    id: str
    name: str
    family: ArchitectureFamily
    description: str = ""
    parent_candidates: tuple[str, ...] = ()
    builder: str | None = None
    builder_params: dict[str, Any] = Field(default_factory=dict)
    conditions: OperatingConditions
    materials: dict[str, MaterialSpec]
    components: tuple[Component, ...]
    couplings: tuple[Coupling, ...] = ()
    operations: tuple[Operation, ...]
    cell: QuantumCell
    integration: IntegrationSpec = IntegrationSpec()
    manufacturing: ManufacturingSpec = ManufacturingSpec()
    cost_inputs: CostInputs = CostInputs()
    error_budget: ErrorBudgetInputs = ErrorBudgetInputs()
    qec: QECSpec = QECSpec()
    scaling: ScalingSpec = ScalingSpec()
    parts: tuple[PartSpec, ...] = Field(
        default=(),
        description="further fabricated parts per cell, on top of ``manufacturing`` and "
        "``cost_inputs`` (heterogeneous architectures)",
    )
    tags: tuple[str, ...] = ()
    notes: str | None = None

    @model_validator(mode="after")
    def _check_references(self) -> Candidate:
        comp_ids = [c.id for c in self.components]
        _require_unique(comp_ids, "component id")
        _require_unique([p.name for p in self.parts], "part name")
        _require_unique([c.id for c in self.couplings], "coupling id")
        _require_unique([o.name for o in self.operations], "operation name")
        known = set(comp_ids)
        for comp in self.components:
            if comp.material not in self.materials:
                raise ValueError(
                    f"component {comp.id!r} references unknown material {comp.material!r}"
                )
        couplings = {c.id: c for c in self.couplings}
        for coup in self.couplings:
            for end in (coup.source, coup.target):
                if end not in known:
                    raise ValueError(f"coupling {coup.id!r} references unknown component {end!r}")
        op_names = {o.name for o in self.operations}
        for op in self.operations:
            for target in op.targets:
                if target not in known:
                    raise ValueError(f"operation {op.name!r} targets unknown component {target!r}")
            if op.coupling is not None and op.coupling not in couplings:
                raise ValueError(f"operation {op.name!r} uses unknown coupling {op.coupling!r}")
            missing = set(op.source_operations) - op_names
            if missing:
                raise ValueError(
                    f"operation {op.name!r} composes unknown operations {sorted(missing)}"
                )
        for name in (self.cell.data_component, self.cell.ancilla_component):
            if name is not None and name not in known:
                raise ValueError(f"cell references unknown component {name!r}")
        missing_ops = self.cell.operation_names() - op_names
        if missing_ops:
            raise ValueError(f"cell references unknown operations {sorted(missing_ops)}")
        return self

    # ------------------------------------------------------------ lookups
    def component(self, component_id: str) -> Component:
        for comp in self.components:
            if comp.id == component_id:
                return comp
        raise KeyError(component_id)

    def coupling(self, coupling_id: str) -> Coupling:
        for coup in self.couplings:
            if coup.id == coupling_id:
                return coup
        raise KeyError(coupling_id)

    def operation(self, name: str) -> Operation:
        for op in self.operations:
            if op.name == name:
                return op
        raise KeyError(name)

    def material_of(self, component_id: str) -> Any:
        return self.materials[self.component(component_id).material]

    def platforms(self) -> list[str]:
        """Physical platforms used for quantum functions (sorted, unique): qubit carriers
        ('endohedral fullerene', 'V_Si- in 4H-SiC', ...) plus photonic or microwave links
        used for gates or module interconnect."""
        return sorted(set(self.role_platforms().values()) - {"none"})

    def cell_platforms(self) -> list[str]:
        """Platforms performing the functions inside a cell (all roles except the module
        interconnect). Two or more: a heterogeneous architecture."""
        roles = self.role_platforms()
        roles.pop("interconnect")
        return sorted(set(roles.values()) - {"none"})

    def role_platforms(self) -> dict[str, str]:
        """Which platform performs each quantum function of the cell (see docs/heterogeneous.md)."""

        def carrier(component_id: str | None) -> str:
            if component_id is None:
                return "none"
            return _platform_label(self.materials, self.component(component_id).material)

        def last_target(names: tuple[str, ...], kind: OperationKind) -> str | None:
            for name in reversed(names):
                op = self.operation(name)
                if op.kind is kind:
                    # spin-transfer initialisation: the polarisation comes from its source op
                    sources = [s for s in op.source_operations if self.operation(s).kind is kind]
                    return last_target(tuple(sources), kind) if sources else op.targets[0]
            return None

        roles = {
            "memory": carrier(self.cell.data_component),
            "processor": carrier(self.cell.ancilla_component or self.cell.data_component),
            "readout": carrier(last_target(self.cell.measurement, OperationKind.READOUT)),
            "initialization": carrier(last_target(self.cell.reset, OperationKind.INITIALIZATION)),
        }
        coupler = "none"
        for name in self.cell.two_qubit_gate:
            op = self.operation(name)
            if op.intercell and op.coupling is not None:
                optical = self.coupling(op.coupling).mechanism is CouplingMechanism.OPTICAL
                coupler = "photonic" if optical else carrier(op.targets[0])
        roles["coupler"] = coupler
        roles["interconnect"] = _INTERCONNECT_PLATFORMS.get(
            self.scaling.module.interconnect, "none"
        )
        for comp in self.components:  # carriers outside the named roles (e.g. photonic modes)
            if comp.dof is not DegreeOfFreedom.CLASSICAL and comp.id not in {
                self.cell.data_component,
                self.cell.ancilla_component,
            }:
                roles.setdefault(f"carrier:{comp.id}", carrier(comp.id))
        return roles

    def cell_operations(self) -> list[Operation]:
        return [self.operation(n) for n in sorted(self.cell.operation_names())]

    def active_components(self) -> list[Component]:
        """Components that carry quantum information or are needed by cell operations."""
        used = {self.cell.data_component}
        if self.cell.ancilla_component:
            used.add(self.cell.ancilla_component)
        for op in self.cell_operations():
            used.update(op.targets)
        return [c for c in self.components if c.id in used]

    # ------------------------------------------------------------ provenance
    def iter_estimates(self) -> Iterator[tuple[str, Estimate]]:
        """Yield ``(path, estimate)`` for every estimate in the candidate."""
        yield from _walk(self, "")

    @property
    def contains_toy(self) -> bool:
        return any(est.contains_toy for _, est in self.iter_estimates())

    def physics_hash(self) -> str:
        """Hash of everything that determines the physical-layer evaluation (excludes QEC and
        scale-out settings and labels). Used to seed common random numbers across QEC and
        scaling variants of the same cell."""
        payload = self.model_dump(
            mode="json",
            exclude={
                "id",
                "name",
                "description",
                "parent_candidates",
                "tags",
                "notes",
                "qec",
                "scaling",
            },
        )
        payload.pop("builder_params", None)
        return stable_hash(payload)

    def content_hash(self) -> str:
        payload = self.model_dump(mode="json", exclude={"id", "parent_candidates"})
        return stable_hash(payload)


def make_candidate_id(family: ArchitectureFamily, payload: Any) -> str:
    prefix = {
        ArchitectureFamily.ENDOHEDRAL_FULLERENE: "fullerene",
        ArchitectureFamily.DIAMOND_COLOR_CENTER: "diamond",
        ArchitectureFamily.SIC_DEFECT: "sic",
        ArchitectureFamily.MOLECULAR_SPIN: "molspin",
        ArchitectureFamily.PHOTONIC: "photonic",
        ArchitectureFamily.HYBRID_SPIN_PHOTONIC: "hybrid-sp",
        ArchitectureFamily.HYBRID_NUCLEAR_ELECTRON: "hybrid-ne",
        ArchitectureFamily.SUPERCONDUCTING: "sc-ref",
        ArchitectureFamily.SEMICONDUCTOR_SPIN: "si-ref",
        ArchitectureFamily.HETEROGENEOUS: "hetero",
    }.get(family, "candidate")
    return f"{prefix}-{stable_hash(payload, length=10)}"


#: Module interconnects that are a technology of their own (on-chip links are not).
_INTERCONNECT_PLATFORMS = {
    InterconnectKind.PHOTONIC: "photonic",
    InterconnectKind.MICROWAVE: "microwave link",
}


def _platform_label(materials: dict[str, Any], key: str) -> str:
    spec = materials[key]
    kind = getattr(spec, "kind", "material")
    if kind == "point_defect":
        if " in " in spec.name:
            return str(spec.name)
        host = materials.get(getattr(spec, "host", ""))
        return f"{spec.name} in {getattr(host, 'host', getattr(spec, 'host', '?'))}"
    if kind == "molecule":
        return f"molecule ({spec.name})"
    if kind == "semiconductor_device":
        return f"semiconductor device ({getattr(spec, 'host', None) or spec.name})"
    return {
        "endohedral_fullerene": "endohedral fullerene",
        "photonic": "photonic",  # photonic qubits and optical links: one technology
        "superconducting_circuit": "superconducting circuit",
        "crystal": f"crystal ({getattr(spec, 'host', spec.name)})",
    }.get(kind, str(kind))


def _require_unique(items: list[str], what: str) -> None:
    seen: set[str] = set()
    for item in items:
        if item in seen:
            raise ValueError(f"duplicate {what} {item!r}")
        seen.add(item)


def _walk(obj: Any, path: str) -> Iterator[tuple[str, Estimate]]:
    if isinstance(obj, Estimate):
        yield path, obj
        return
    if isinstance(obj, BaseModel):
        for name in type(obj).model_fields:
            yield from _walk(getattr(obj, name), f"{path}.{name}" if path else name)
        return
    if isinstance(obj, dict):
        for key, value in obj.items():
            yield from _walk(value, f"{path}[{key}]")
        return
    if isinstance(obj, list | tuple):
        for index, value in enumerate(obj):
            key = getattr(value, "id", None) or getattr(value, "name", None) or index
            yield from _walk(value, f"{path}[{key}]")
