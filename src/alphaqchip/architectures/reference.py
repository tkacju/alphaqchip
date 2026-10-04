"""Cryogenic reference architectures (sanity checks; violate the 300 K constraint).

The qubit sits on a fixed cryogenic ``thermal_stage``. Gate, readout and reset
figures are explicit (toy) inputs, so the pipeline's QEC and cost layers can be
checked against a platform where below-threshold operation is established.
"""

from __future__ import annotations

from pydantic import Field

from alphaqchip.architectures.base import (
    BuildInfo,
    CommonParams,
    DriveBlock,
    InitBlock,
    LinkBlock,
    ReadoutBlock,
    coupling_from_link,
    drive_op,
    init_op,
    readout_op,
    register_builder,
    two_qubit_op,
)
from alphaqchip.architectures.spin_site import assemble_candidate
from alphaqchip.candidates import SemiconductorDeviceSpec, SuperconductingCircuitSpec
from alphaqchip.candidates.hybrid import Subsystem
from alphaqchip.core.enums import ArchitectureFamily, ComponentRole, DegreeOfFreedom
from alphaqchip.core.estimate import DimensionlessEstimate, TemperatureEstimate
from alphaqchip.core.models import (
    Candidate,
    CoherenceProperties,
    Component,
    QuantumCell,
    SpinProperties,
)

SUPERCONDUCTING = "superconducting_reference"
SILICON = "silicon_spin_reference"


class ReferenceParams(CommonParams):
    stage_temperature: TemperatureEstimate
    max_operating_temperature: TemperatureEstimate | None = None
    coherence: CoherenceProperties
    single_qubit: DriveBlock
    link: LinkBlock
    initialization: InitBlock
    readout: ReadoutBlock


class SuperconductingParams(ReferenceParams):
    circuit: str = "transmon"
    junction: str | None = "Al/AlOx/Al"
    substrate: str | None = None


class SiliconSpinParams(ReferenceParams):
    device: str = "Si/SiGe quantum dot"
    g_iso: DimensionlessEstimate
    silicon29_fraction: float | None = Field(default=None, ge=0, le=1)


def _reference_candidate(
    params: ReferenceParams,
    info: BuildInfo,
    *,
    family: ArchitectureFamily,
    builder: str,
    material: object,
    dof: DegreeOfFreedom,
    label: str,
    spin: SpinProperties | None = None,
) -> Candidate:
    qubit = Component(
        id="q",
        role=ComponentRole.DATA_QUBIT,
        dof=dof,
        label=label,
        material="device",
        spin=spin,
        coherence=params.coherence,
        thermal_stage=params.stage_temperature,
        max_operating_temperature=params.max_operating_temperature,
    )
    subsystem = Subsystem(
        {"device": material},  # type: ignore[dict-item]
        (qubit,),
        (coupling_from_link("bus", "q", "q", params.link, intercell=True),),
        (
            drive_op("x", "q", params.single_qubit),
            two_qubit_op("cz", ("q", "q"), "bus", params.link, intercell=True),
            init_op("reset", "q", params.initialization),
            readout_op("measure", "q", params.readout),
        ),
    )
    cell = QuantumCell(
        data_component="q",
        single_qubit_gate=("x",),
        two_qubit_gate=("cz",),
        measurement=("measure",),
        reset=("reset",),
    )
    return assemble_candidate(
        params, info, family=family, builder=builder, subsystem=subsystem, cell=cell
    )


@register_builder(
    SUPERCONDUCTING,
    ArchitectureFamily.SUPERCONDUCTING,
    SuperconductingParams,
    "Cryogenic reference: superconducting qubit on a millikelvin stage",
)
def build_superconducting_reference(params: SuperconductingParams, info: BuildInfo) -> Candidate:
    material = SuperconductingCircuitSpec(
        name=params.circuit,
        circuit=params.circuit,
        junction=params.junction,
        substrate=params.substrate,
    )
    return _reference_candidate(
        params,
        info,
        family=ArchitectureFamily.SUPERCONDUCTING,
        builder=SUPERCONDUCTING,
        material=material,
        dof=DegreeOfFreedom.SUPERCONDUCTING_CIRCUIT,
        label=f"{params.circuit} qubit",
    )


@register_builder(
    SILICON,
    ArchitectureFamily.SEMICONDUCTOR_SPIN,
    SiliconSpinParams,
    "Cryogenic reference: electron spin in a silicon quantum dot",
)
def build_silicon_reference(params: SiliconSpinParams, info: BuildInfo) -> Candidate:
    isotopes = {}
    if params.silicon29_fraction is not None:
        f29 = params.silicon29_fraction
        isotopes["Si"] = {28: 1.0 - f29, 29: f29}
    material = SemiconductorDeviceSpec(
        name=params.device,
        device=params.device,
        host="Si",
        composition={"Si": 1.0},
        isotopes=isotopes,
    )
    spin = SpinProperties(spin=0.5, g_iso=params.g_iso)
    return _reference_candidate(
        params,
        info,
        family=ArchitectureFamily.SEMICONDUCTOR_SPIN,
        builder=SILICON,
        material=material,
        dof=DegreeOfFreedom.ELECTRON_SPIN,
        label="electron spin in Si quantum dot",
        spin=spin,
    )
