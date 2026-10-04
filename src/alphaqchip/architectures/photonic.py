"""Generic photonic qubit architecture (dual-rail photons, probabilistic fusion).

The surface-code toy QEC model does not describe fusion-based codes; the cell
noise stage flags this mismatch. The architecture is included so that the
*constraint* side is exercised: photon detectors may need a cryogenic stage
(SNSPD) even though sources and waveguides run warm.
"""

from __future__ import annotations

from typing import Literal

from pydantic import Field, model_validator

from alphaqchip.architectures.base import (
    BuildInfo,
    CommonParams,
    DriveBlock,
    InitBlock,
    LinkBlock,
    ReadoutBlock,
    _Params,
    coupling_from_link,
    drive_op,
    init_op,
    readout_op,
    register_builder,
    two_qubit_op,
)
from alphaqchip.architectures.spin_site import assemble_candidate
from alphaqchip.candidates import MaterialSpec, PhotonicElementSpec
from alphaqchip.candidates.hybrid import Subsystem
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    CouplingMechanism,
    DegreeOfFreedom,
)
from alphaqchip.core.estimate import (
    FrequencyEstimate,
    LengthEstimate,
    ProbabilityEstimate,
    TemperatureEstimate,
)
from alphaqchip.core.models import Candidate, Component, QuantumCell

BUILDER = "photonic_fusion_cell"


class DetectorBlock(_Params):
    detector_type: Literal["snspd", "spad", "apd", "pin"]
    stage_temperature: TemperatureEstimate
    max_operating_temperature: TemperatureEstimate | None = None
    detection_efficiency: ProbabilityEstimate
    dark_count_rate: FrequencyEstimate | None = None


class PhotonicParams(CommonParams):
    platform: str = "SiN"
    wavelength: LengthEstimate
    detector: DetectorBlock
    source: InitBlock
    phase_shift: DriveBlock
    fusion: LinkBlock
    detection: ReadoutBlock
    delay_line_loss_per_round: ProbabilityEstimate = Field(
        description="Photon loss while stored between rounds (idle error)."
    )

    @model_validator(mode="after")
    def _optical(self) -> PhotonicParams:
        if self.fusion.mechanism is not CouplingMechanism.OPTICAL:
            raise ValueError("fusion.mechanism must be 'optical'")
        return self


@register_builder(
    BUILDER,
    ArchitectureFamily.PHOTONIC,
    PhotonicParams,
    "Photonic qubits with heralded fusion; detectors on their own thermal stage",
)
def build_photonic_cell(params: PhotonicParams, info: BuildInfo) -> Candidate:
    det = params.detector
    materials: dict[str, MaterialSpec] = {
        "source": PhotonicElementSpec(
            name="photon source",
            element="source",
            platform=params.platform,
            wavelength=params.wavelength,
        ),
        "waveguide": PhotonicElementSpec(
            name="waveguide circuit", element="waveguide", platform=params.platform
        ),
        "detector": PhotonicElementSpec(
            name=f"{det.detector_type} detector",
            element="detector",
            detector_type=det.detector_type,
            detection_efficiency=det.detection_efficiency,
            dark_count_rate=det.dark_count_rate,
        ),
    }
    components = (
        Component(
            id="photon",
            role=ComponentRole.PHOTONIC_QUBIT,
            dof=DegreeOfFreedom.PHOTON,
            label="dual-rail photonic qubit",
            material="source",
        ),
        Component(
            id="circuit",
            role=ComponentRole.COUPLER,
            dof=DegreeOfFreedom.CLASSICAL,
            label="linear-optical circuit",
            material="waveguide",
        ),
        Component(
            id="detector",
            role=ComponentRole.READOUT_UNIT,
            dof=DegreeOfFreedom.CLASSICAL,
            label=f"{det.detector_type} single-photon detector",
            material="detector",
            thermal_stage=det.stage_temperature,
            max_operating_temperature=det.max_operating_temperature,
        ),
    )
    couplings = (
        coupling_from_link("fusion_link", "photon", "photon", params.fusion, intercell=True),
    )
    operations = (
        init_op("generate", "photon", params.source),
        drive_op("phase", "photon", params.phase_shift),
        two_qubit_op(
            "fusion",
            ("photon", "photon"),
            "fusion_link",
            params.fusion,
            intercell=True,
            mechanism="type-II fusion",
        ),
        readout_op("detect", "photon", params.detection),
    )
    cell = QuantumCell(
        data_component="photon",
        single_qubit_gate=("phase",),
        two_qubit_gate=("fusion",),
        measurement=("detect",),
        reset=("generate",),
        notes="surface-code mapping of a fusion-based scheme is a placeholder",
    )
    if params.error_budget.idle_error_per_round is None:
        budget = params.error_budget.model_copy(
            update={"idle_error_per_round": params.delay_line_loss_per_round}
        )
        params = params.model_copy(update={"error_budget": budget})
    return assemble_candidate(
        params,
        info,
        family=ArchitectureFamily.PHOTONIC,
        builder=BUILDER,
        subsystem=Subsystem(materials, components, couplings, operations),
        cell=cell,
    )
