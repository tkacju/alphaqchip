"""Generic spin site: electron spin (+ optional nuclear memory) per unit cell.

Unit-cell graph (``intercell`` edge connects to the neighbouring cell)::

    n --hyperfine-- e ==link== e(neighbour) --hyperfine-- n(neighbour)

which is the chain "nuclear memory <-> electron ancilla <-> electron ancilla
<-> nuclear memory" when tiled. Used by the fullerene, diamond, SiC and
molecular-spin families; family modules only add material specifications.

Cell mapping (TOY composition, see docs/physics_contracts.md):

* data in the electron: 1q = x_e, 2q = link, measure = readout_e, reset = init_e
* data in the nucleus:  1q = x_n, 2q = cnot_en + link + cnot_en,
  measure = cnot_en + readout_e, reset = init_e + 3 x cnot_en (swap from a
  freshly initialised electron)
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

from pydantic import Field, model_validator

from alphaqchip.architectures.base import (
    BuildInfo,
    CommonParams,
    DriveBlock,
    InitBlock,
    LinkBlock,
    ReadoutBlock,
    SpinBlock,
    _Params,
    coupling_from_link,
    drive_op,
    init_op,
    readout_op,
    two_qubit_op,
)
from alphaqchip.candidates import MaterialSpec
from alphaqchip.candidates.hybrid import Subsystem
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    CouplingMechanism,
    DegreeOfFreedom,
    OperationKind,
)
from alphaqchip.core.estimate import Estimate, FrequencyEstimate
from alphaqchip.core.models import (
    Candidate,
    Component,
    Coupling,
    Operation,
    QuantumCell,
    make_candidate_id,
)


class SiteBlock(_Params):
    """Physical description of one spin site (no global conditions)."""

    electron: SpinBlock
    nuclear: SpinBlock | None = None
    hyperfine: FrequencyEstimate | None = Field(
        default=None, description="isotropic e-n coupling A (Hz)"
    )
    data_qubit: Literal["electron", "nuclear"] = "electron"
    electron_drive: DriveBlock
    nuclear_drive: DriveBlock | None = None
    en_gate: DriveBlock = DriveBlock(mechanism="hyperfine_selective_pulse")
    link: LinkBlock | None = Field(
        default=None, description="entangling coupling to the neighbouring cell"
    )
    initialization: InitBlock
    readout: ReadoutBlock

    @model_validator(mode="after")
    def _check_nuclear(self) -> SiteBlock:
        if self.nuclear is not None and self.hyperfine is None:
            raise ValueError("a nuclear memory needs the hyperfine coupling 'hyperfine'")
        if self.data_qubit == "nuclear" and (self.nuclear is None or self.nuclear_drive is None):
            raise ValueError("data_qubit='nuclear' requires 'nuclear' and 'nuclear_drive'")
        return self


class SpinSiteParams(CommonParams, SiteBlock):
    @model_validator(mode="after")
    def _needs_link(self) -> SpinSiteParams:
        if self.link is None:
            raise ValueError(
                "a stand-alone spin site needs 'link' (coupling to neighbouring cells)"
            )
        return self


@dataclass(frozen=True)
class SiteMaterials:
    materials: dict[str, MaterialSpec]
    electron_material: str
    nuclear_material: str
    electron_label: str
    nuclear_label: str = ""
    nuclear_spin: float | None = None
    nuclear_gamma: Estimate | None = None


@dataclass(frozen=True)
class SiteCell:
    single: tuple[str, ...]
    two: tuple[str, ...]
    measurement: tuple[str, ...]
    reset: tuple[str, ...]


def site_subsystem(
    site: SiteBlock, mats: SiteMaterials, *, include_link: bool = True
) -> tuple[Subsystem, SiteCell]:
    has_nuclear = site.nuclear is not None
    e_role = (
        ComponentRole.ELECTRON_ANCILLA if site.data_qubit == "nuclear" else ComponentRole.DATA_QUBIT
    )
    components = [
        Component(
            id="e",
            role=e_role,
            dof=DegreeOfFreedom.ELECTRON_SPIN,
            label=mats.electron_label,
            material=mats.electron_material,
            spin=site.electron.spin_properties(),
            coherence=site.electron.coherence,
            max_operating_temperature=site.electron.max_operating_temperature,
        )
    ]
    couplings: list[Coupling] = []
    operations: list[Operation] = [drive_op("x_e", "e", site.electron_drive)]
    if has_nuclear:
        nuc = site.nuclear
        assert nuc is not None
        components.append(
            Component(
                id="n",
                role=ComponentRole.NUCLEAR_MEMORY,
                dof=DegreeOfFreedom.NUCLEAR_SPIN,
                label=mats.nuclear_label,
                material=mats.nuclear_material,
                spin=nuc.spin_properties(spin=mats.nuclear_spin, gamma=mats.nuclear_gamma),
                coherence=nuc.coherence,
                max_operating_temperature=nuc.max_operating_temperature,
            )
        )
        couplings.append(
            Coupling(
                id="hf",
                source="e",
                target="n",
                mechanism=CouplingMechanism.HYPERFINE,
                strength=site.hyperfine,
            )
        )
        operations.append(
            Operation(
                name="cnot_en",
                kind=OperationKind.GATE_2Q,
                targets=("e", "n"),
                coupling="hf",
                mechanism=site.en_gate.mechanism,
                duration=site.en_gate.duration,
                error=site.en_gate.error,
                control_error=site.en_gate.control_error,
                demonstration=site.en_gate.demonstration,
            )
        )
        if site.nuclear_drive is not None:
            operations.append(drive_op("x_n", "n", site.nuclear_drive))
    operations.append(init_op("init_e", "e", site.initialization))
    operations.append(readout_op("readout_e", "e", site.readout))
    link_name = "cz_ee"
    if include_link:
        if site.link is None:
            raise ValueError("site has no link block")
        couplings.append(coupling_from_link("link", "e", "e", site.link, intercell=True))
        link_name = "ent_ee" if site.link.mechanism is CouplingMechanism.OPTICAL else "cz_ee"
        operations.append(two_qubit_op(link_name, ("e", "e"), "link", site.link, intercell=True))
    if site.data_qubit == "nuclear":
        cell = SiteCell(
            single=("x_n",),
            two=("cnot_en", link_name, "cnot_en"),
            measurement=("cnot_en", "readout_e"),
            reset=("init_e", "cnot_en", "cnot_en", "cnot_en"),
        )
    else:
        cell = SiteCell(
            single=("x_e",), two=(link_name,), measurement=("readout_e",), reset=("init_e",)
        )
    return Subsystem(mats.materials, tuple(components), tuple(couplings), tuple(operations)), cell


def assemble_candidate(
    params: CommonParams,
    info: BuildInfo,
    *,
    family: ArchitectureFamily,
    builder: str,
    subsystem: Subsystem,
    cell: QuantumCell,
    extra_components: Sequence[Component] = (),
    extra_couplings: Sequence[Coupling] = (),
) -> Candidate:
    payload = {"builder": builder, "params": info.config_params}
    integration = params.integration
    link = getattr(params, "link", None)
    if integration.cell_pitch is None and link is not None and link.distance is not None:
        # near-field links: the cell pitch is the coupling distance
        integration = integration.model_copy(update={"cell_pitch": link.distance})
    return Candidate(
        id=make_candidate_id(family, payload),
        name=info.name,
        family=family,
        description=info.description,
        parent_candidates=info.parents,
        builder=builder,
        builder_params=info.config_params,
        conditions=params.conditions(),
        materials=subsystem.materials,
        components=(*subsystem.components, *extra_components),
        couplings=(*subsystem.couplings, *extra_couplings),
        operations=subsystem.operations,
        cell=cell,
        integration=integration,
        manufacturing=params.manufacturing,
        cost_inputs=params.cost_inputs,
        error_budget=params.error_budget,
        qec=params.qec,
        scaling=params.scaling,
        tags=info.tags,
    )


def build_spin_site(
    params: SpinSiteParams,
    info: BuildInfo,
    *,
    family: ArchitectureFamily,
    builder: str,
    materials: SiteMaterials,
    extra_components: Sequence[Component] = (),
    extra_couplings: Sequence[Coupling] = (),
) -> Candidate:
    subsystem, site_cell = site_subsystem(params, materials)
    cell = QuantumCell(
        data_component="n" if params.data_qubit == "nuclear" else "e",
        ancilla_component="e" if params.data_qubit == "nuclear" else None,
        single_qubit_gate=site_cell.single,
        two_qubit_gate=site_cell.two,
        measurement=site_cell.measurement,
        reset=site_cell.reset,
    )
    return assemble_candidate(
        params,
        info,
        family=family,
        builder=builder,
        subsystem=subsystem,
        cell=cell,
        extra_components=extra_components,
        extra_couplings=extra_couplings,
    )
