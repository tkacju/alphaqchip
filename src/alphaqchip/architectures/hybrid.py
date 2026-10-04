"""Hybrid architectures assembled from heterogeneous subsystems.

* ``hybrid_spin_photonic``: SiC defect modules (electron + nuclear memory)
  entangled by heralded photonic links; detectors sit on their own stage.
* ``fullerene_sic_hybrid``: 15N@C60-type nuclear memory and fullerene
  electron ancilla, with a SiC defect as initialisation/readout interface::

      f.n --hf-- f.e ==dipolar(intercell)== f.e(neighbour)
                  |
               iface (dipolar)
                  |
                 v.e  (optically initialised and read out)

Interface placement at nanometre distances is hypothetical; the seed files
mark it so.
"""

from __future__ import annotations

from pydantic import model_validator

from alphaqchip.architectures.base import (
    BuildInfo,
    CommonParams,
    LinkBlock,
    coupling_from_link,
    register_builder,
    two_qubit_op,
)
from alphaqchip.architectures.fullerene import FullereneSiteBlock, fullerene_site_materials
from alphaqchip.architectures.photonic import DetectorBlock
from alphaqchip.architectures.sic import SicMaterialBlock, SicSiteBlock, sic_site_materials
from alphaqchip.architectures.spin_site import SpinSiteParams, assemble_candidate, site_subsystem
from alphaqchip.candidates import MaterialSpec, PhotonicElementSpec
from alphaqchip.candidates.hybrid import Subsystem, merge, op_name
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    CouplingMechanism,
    DegreeOfFreedom,
    InitializationMechanism,
    OperationKind,
)
from alphaqchip.core.models import Candidate, Component, Operation, QuantumCell

SPIN_PHOTONIC = "hybrid_spin_photonic"
FULLERENE_SIC = "fullerene_sic_hybrid"


def detector_subsystem(detector: DetectorBlock) -> Subsystem:
    materials: dict[str, MaterialSpec] = {
        "detector": PhotonicElementSpec(
            name=f"{detector.detector_type} detector",
            element="detector",
            detector_type=detector.detector_type,
            detection_efficiency=detector.detection_efficiency,
            dark_count_rate=detector.dark_count_rate,
        ),
        "fiber": PhotonicElementSpec(name="optical interconnect", element="interconnect"),
    }
    components = (
        Component(
            id="detector",
            role=ComponentRole.READOUT_UNIT,
            dof=DegreeOfFreedom.CLASSICAL,
            label=f"{detector.detector_type} heralding detector",
            material="detector",
            thermal_stage=detector.stage_temperature,
            max_operating_temperature=detector.max_operating_temperature,
        ),
        Component(
            id="interconnect",
            role=ComponentRole.COUPLER,
            dof=DegreeOfFreedom.CLASSICAL,
            label="photonic interconnect",
            material="fiber",
        ),
    )
    return Subsystem(materials, components)


class HybridSpinPhotonicParams(SpinSiteParams, SicMaterialBlock):
    detector: DetectorBlock

    @model_validator(mode="after")
    def _optical_link(self) -> HybridSpinPhotonicParams:
        if self.link is None or self.link.mechanism is not CouplingMechanism.OPTICAL:
            raise ValueError("hybrid spin-photonic modules need an optical 'link'")
        return self


@register_builder(
    SPIN_PHOTONIC,
    ArchitectureFamily.HYBRID_SPIN_PHOTONIC,
    HybridSpinPhotonicParams,
    "SiC spin modules entangled by heralded photonic links",
)
def build_hybrid_spin_photonic(params: HybridSpinPhotonicParams, info: BuildInfo) -> Candidate:
    mats = sic_site_materials(params, has_nuclear=params.nuclear is not None)
    spins, site_cell = site_subsystem(params, mats)
    subsystem = merge([spins, detector_subsystem(params.detector)])
    data = "n" if params.data_qubit == "nuclear" else "e"
    cell = QuantumCell(
        data_component=data,
        ancilla_component="e" if data == "n" else None,
        single_qubit_gate=site_cell.single,
        two_qubit_gate=site_cell.two,
        measurement=site_cell.measurement,
        reset=site_cell.reset,
    )
    return assemble_candidate(
        params,
        info,
        family=ArchitectureFamily.HYBRID_SPIN_PHOTONIC,
        builder=SPIN_PHOTONIC,
        subsystem=subsystem,
        cell=cell,
    )


class FullereneSicHybridParams(CommonParams):
    fullerene: FullereneSiteBlock
    interface_defect: SicSiteBlock
    interface: LinkBlock

    @model_validator(mode="after")
    def _check(self) -> FullereneSicHybridParams:
        if self.fullerene.nuclear is None or self.fullerene.data_qubit != "nuclear":
            raise ValueError("fullerene block must hold the data in its nuclear memory")
        if self.fullerene.link is None:
            raise ValueError("fullerene block needs 'link' (fullerene-fullerene coupling)")
        if self.interface.mechanism is CouplingMechanism.OPTICAL:
            raise ValueError("interface coupling must be a near-field (non-optical) coupling")
        return self


@register_builder(
    FULLERENE_SIC,
    ArchitectureFamily.HYBRID_NUCLEAR_ELECTRON,
    FullereneSicHybridParams,
    "Fullerene nuclear memory + fullerene electron ancilla + SiC optical interface",
)
def build_fullerene_sic_hybrid(params: FullereneSicHybridParams, info: BuildInfo) -> Candidate:
    f_sub, f_cell = site_subsystem(
        params.fullerene, fullerene_site_materials(params.fullerene, has_nuclear=True)
    )
    v_sub, _ = site_subsystem(
        params.interface_defect,
        sic_site_materials(
            params.interface_defect, has_nuclear=params.interface_defect.nuclear is not None
        ),
        include_link=False,
    )
    merged = merge([f_sub.prefixed("f"), v_sub.prefixed("v")])
    iface = coupling_from_link("iface", "f.e", "v.e", params.interface, intercell=False)
    swap = two_qubit_op(
        "swap_fv",
        ("f.e", "v.e"),
        "iface",
        params.interface,
        intercell=False,
        mechanism="dipolar swap",
    )
    transfer_init = Operation(
        name="init_f_e",
        kind=OperationKind.INITIALIZATION,
        targets=("f.e",),
        mechanism="polarisation transfer from optically pumped interface defect",
        initialization=InitializationMechanism.SPIN_TRANSFER,
        source_operations=(op_name("v", "init_e"), "swap_fv"),
        demonstration=params.interface.demonstration,
    )
    subsystem = Subsystem(
        merged.materials,
        merged.components,
        (*merged.couplings, iface),
        (*merged.operations, swap, transfer_init),
    )
    cnot = op_name("f", "cnot_en")
    link_op = op_name("f", f_cell.two[1])
    cell = QuantumCell(
        data_component="f.n",
        ancilla_component="f.e",
        single_qubit_gate=(op_name("f", "x_n"),),
        two_qubit_gate=(cnot, link_op, cnot),
        measurement=(cnot, "swap_fv", op_name("v", "readout_e")),
        reset=("init_f_e", cnot, cnot, cnot),
        notes="interface defect initialises and reads out the fullerene electron ancilla",
    )
    return assemble_candidate(
        params,
        info,
        family=ArchitectureFamily.HYBRID_NUCLEAR_ELECTRON,
        builder=FULLERENE_SIC,
        subsystem=subsystem,
        cell=cell,
    )
