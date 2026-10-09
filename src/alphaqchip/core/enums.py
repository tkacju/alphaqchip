"""Enumerations shared across AlphaQChip.

String enums serialise as plain strings, which keeps JSON/YAML/Parquet records
readable and stable across versions.
"""

from __future__ import annotations

from enum import IntEnum, StrEnum


class FidelityLevel(IntEnum):
    """Method class that produced an estimate.

    This is *not* a measure of accuracy (accuracy lives in the uncertainty).
    Derived quantities inherit the lowest fidelity among their inputs.
    """

    F0_EMPIRICAL = 0  # literature / empirical / heuristic / toy surrogate
    F1_ML_SURROGATE = 1
    F2_ML_POTENTIAL = 2  # NequIP, MACE
    F3_DFT = 3
    F4_HIGH_LEVEL_QC = 4  # CASSCF, NEVPT2, CC
    F5_OPEN_SYSTEM = 5  # explicit spin bath / open-system / device simulation
    F6_EXPERIMENT = 6


class SourceType(StrEnum):
    TOY = "toy"  # synthetic placeholder, no scientific meaning
    HEURISTIC = "heuristic"  # simple analytic rule of thumb
    LITERATURE = "literature"  # curated from a reference (reference required)
    EXPERT_ESTIMATE = "expert_estimate"
    SURROGATE = "surrogate"  # ML surrogate prediction
    SIMULATION = "simulation"  # physics simulator output
    EXPERIMENT = "experiment"  # measured (reference required)
    DERIVED = "derived"  # computed by the pipeline from other estimates
    PHYSICAL_CONSTANT = "physical_constant"  # CODATA / nuclear data tables
    DESIGN_CHOICE = "design_choice"  # a decision (e.g. spacing chosen by the optimizer)
    # strict evaluation (alphaqchip.strict): explicit values standing in for an unknown
    BOUND = "bound"  # optimistic limit (error 0, duration 0, unlimited coherence)
    REQUIREMENT = "requirement"  # the value the unknown must reach (a target, not a finding)


#: Source types that describe definitions or decisions rather than knowledge of
#: the physical system. They never lower the fidelity of a derived quantity.
NEUTRAL_SOURCES = frozenset(
    {
        SourceType.PHYSICAL_CONSTANT,
        SourceType.DESIGN_CHOICE,
        SourceType.BOUND,
        SourceType.REQUIREMENT,
    }
)


class MeasurementBasis(StrEnum):
    """Whether a number comes from a single quantum system or an ensemble average."""

    SINGLE_SYSTEM = "single_system"
    ENSEMBLE = "ensemble"
    NOT_APPLICABLE = "not_applicable"
    UNKNOWN = "unknown"


class ArchitectureFamily(StrEnum):
    ENDOHEDRAL_FULLERENE = "endohedral_fullerene"
    DIAMOND_COLOR_CENTER = "diamond_color_center"
    SIC_DEFECT = "sic_defect"
    MOLECULAR_SPIN = "molecular_spin"
    PHOTONIC = "photonic"
    HYBRID_SPIN_PHOTONIC = "hybrid_spin_photonic"
    HYBRID_NUCLEAR_ELECTRON = "hybrid_nuclear_memory_electron_ancilla"
    HETEROGENEOUS = "heterogeneous"  # role-based composition of several platforms
    SUPERCONDUCTING = "superconducting"
    SEMICONDUCTOR_SPIN = "semiconductor_spin"
    OTHER = "other"


class ComponentRole(StrEnum):
    DATA_QUBIT = "data_qubit"
    NUCLEAR_MEMORY = "nuclear_memory"
    ELECTRON_ANCILLA = "electron_ancilla"
    OPTICAL_EMITTER = "optical_emitter"
    PHOTONIC_QUBIT = "photonic_qubit"
    COUPLER = "coupler"
    RESONATOR = "resonator"
    READOUT_UNIT = "readout_unit"
    SENSOR = "sensor"
    CONTROL = "control"


class DegreeOfFreedom(StrEnum):
    """Physical carrier of the quantum (or classical) degree of freedom."""

    ELECTRON_SPIN = "electron_spin"
    NUCLEAR_SPIN = "nuclear_spin"
    PHOTON = "photon"
    SUPERCONDUCTING_CIRCUIT = "superconducting_circuit"
    CHARGE = "charge"
    PHONON = "phonon"
    CLASSICAL = "classical"  # detectors, electronics, passive optics


class CouplingMechanism(StrEnum):
    MAGNETIC_DIPOLAR = "magnetic_dipolar"
    EXCHANGE = "exchange"
    HYPERFINE = "hyperfine"
    OPTICAL = "optical"  # heralded / photonic link
    ELECTRICAL = "electrical"
    MICROWAVE_PHOTON = "microwave_photon"  # resonator bus
    PHONONIC = "phononic"
    SHARED_NOISE = "shared_noise"  # correlated environment, not a gate resource
    PHYSICAL_ADJACENCY = "physical_adjacency"  # geometry only


#: Mechanisms that can be used as a coherent gate resource.
GATE_MECHANISMS = frozenset(
    {
        CouplingMechanism.MAGNETIC_DIPOLAR,
        CouplingMechanism.EXCHANGE,
        CouplingMechanism.HYPERFINE,
        CouplingMechanism.OPTICAL,
        CouplingMechanism.ELECTRICAL,
        CouplingMechanism.MICROWAVE_PHOTON,
        CouplingMechanism.PHONONIC,
    }
)


class OperationKind(StrEnum):
    GATE_1Q = "gate_1q"
    GATE_2Q = "gate_2q"
    HERALDED_ENTANGLEMENT = "heralded_entanglement"
    INITIALIZATION = "initialization"
    READOUT = "readout"


class InitializationMechanism(StrEnum):
    THERMAL = "thermal"  # Boltzmann polarisation only
    OPTICAL_PUMPING = "optical_pumping"
    SPIN_TRANSFER = "spin_transfer"  # swap from a polarised partner / DNP
    MEASUREMENT_FEEDBACK = "measurement_feedback"
    ACTIVE_RESET = "active_reset"  # e.g. superconducting reset protocols
    PHOTON_SOURCE = "photon_source"  # (heralded) single-photon generation
    NONE = "none"


class ReadoutMechanism(StrEnum):
    OPTICAL_FLUORESCENCE = "optical_fluorescence"
    NUCLEAR_ASSISTED_REPETITIVE = "nuclear_assisted_repetitive"
    SPIN_TO_CHARGE = "spin_to_charge"
    ELECTRICAL_PHOTOCURRENT = "electrical_photocurrent"  # PDMR
    ELECTRICAL_SPIN_TO_CHARGE = "electrical_spin_to_charge"
    DISPERSIVE = "dispersive"  # resonator readout
    PHOTON_DETECTION = "photon_detection"
    ENSEMBLE_INDUCTIVE = "ensemble_inductive"  # conventional ESR, not single-shot
    VIA_ANCILLA = "via_ancilla"  # state mapped to another component, then read
    NONE = "none"


class DemonstrationStatus(StrEnum):
    """Experimental maturity of a capability. Ordered by ``rank``."""

    HYPOTHETICAL = "hypothetical"
    PROPOSED = "proposed"
    DEMONSTRATED_ENSEMBLE = "demonstrated_ensemble"
    DEMONSTRATED_SINGLE = "demonstrated_single"

    @property
    def rank(self) -> int:
        return _DEMONSTRATION_RANK[self]


_DEMONSTRATION_RANK = {
    DemonstrationStatus.HYPOTHETICAL: 0,
    DemonstrationStatus.PROPOSED: 1,
    DemonstrationStatus.DEMONSTRATED_ENSEMBLE: 2,
    DemonstrationStatus.DEMONSTRATED_SINGLE: 3,
}


class QECCodeFamily(StrEnum):
    ROTATED_SURFACE = "rotated_surface"
    REPETITION = "repetition"  # future
    XZZX_SURFACE = "xzzx_surface"  # future: biased noise
    FUSION_BASED = "fusion_based"  # future: photonic
    QLDPC = "qldpc"  # future


class ObjectiveDirection(StrEnum):
    MINIMIZE = "minimize"
    MAXIMIZE = "maximize"


class ConstraintSeverity(StrEnum):
    HARD = "hard"  # decides feasibility
    SOFT = "soft"  # reported, never decides feasibility


class DesignLevel(IntEnum):
    """Decision levels of the (future) hierarchical design agent."""

    MATERIAL = 1  # generate material / molecule
    QUBIT_UNIT_CELL = 2  # generate qubit unit cell
    COUPLING_READOUT = 3  # select coupling / readout
    TOPOLOGY = 4  # construct graph / topology
    PLACEMENT = 5  # physical placement / geometry
    CONTROL = 6  # control parameters
    QEC = 7  # code family / distance
    MANUFACTURING_COST = 8  # manufacturing and cost choices
    SCALE_OUT = 9  # tiles, modules, addressing and interconnect (scaling architecture)


class OptimizationTarget(StrEnum):
    """What a search optimises (see docs/scalability.md)."""

    ISOLATED_QUBIT = "isolated_qubit"  # physical-layer quality of one cell
    LOGICAL_QUBIT = "logical_qubit"  # one fault-tolerant logical qubit
    SCALABLE_ARCHITECTURE = "scalable_architecture"  # many logical qubits (ultimate target)


class ControlScheme(StrEnum):
    """How control lines reach the cells of one tile (line counts in alphaqchip.scaling)."""

    INDIVIDUAL = "individual"  # dedicated line(s) per cell: lines ~ n
    CROSSBAR = "crossbar"  # shared row and column lines: lines ~ 2 sqrt(n)
    FREQUENCY_MULTIPLEXED = "frequency_multiplexed"  # m cells per line: lines ~ n / m
    GLOBAL = "global"  # one shared drive per tile, spectral selection: lines ~ 1


class ReadoutScheme(StrEnum):
    INDIVIDUAL = "individual"  # one channel per cell
    FREQUENCY_MULTIPLEXED = "frequency_multiplexed"  # m cells per channel, read in parallel
    IMAGING = "imaging"  # one detector array (camera) per tile, parallel
    TIME_MULTIPLEXED = "time_multiplexed"  # m cells per channel, read one after another


class CrosstalkRange(StrEnum):
    NEAREST_NEIGHBOUR = "nearest_neighbour"  # residual coupling only to the z neighbours
    POWER_LAW = "power_law"  # residual coupling ~ r^-exponent (dipolar: 3)
    ALL_TO_ALL = "all_to_all"  # shared bus / cavity: every cell couples to every other


class InterconnectKind(StrEnum):
    NONE = "none"  # no module-to-module quantum link: one module must hold everything
    ON_CHIP = "on_chip"  # modules on one substrate (tiled reticles, shuttling)
    FLIP_CHIP = "flip_chip"  # chip-to-chip near-field coupling
    PHOTONIC = "photonic"  # optical links (heralded entanglement, fibres)
    MICROWAVE = "microwave"  # microwave links between modules
