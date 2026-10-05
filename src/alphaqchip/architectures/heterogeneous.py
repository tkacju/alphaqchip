"""Heterogeneous architectures by role: different platforms specialise in quantum functions.

A platform library (``params.platforms``) holds spin-site platforms - endohedral
fullerene, molecular spin, SiC V_Si, diamond NV - each with its carriers
(electron, optional nuclear memory), drives, initialisation, readout, optional
inter-cell ``link`` and its own fabrication, cost and scale-out descriptors.
Entries may be single-platform seed configs pulled in with Hydra
(``/architecture/sic/sic_vsi@params.platforms.sic``). A role assignment
(``params.roles``) says which platform serves as

* ``memory``          data qubit between QEC rounds (``<platform>.nuclear`` or ``.electron``)
* ``processor``       QEC ancilla and entangling partner (an electron)
* ``readout``         platform whose electron's native single-shot readout is used
* ``initialization``  platform whose electron's native initialisation is used
* ``coupler``         platform whose ``link`` entangles neighbouring cells (v1: the processor)
* ``interconnect``    platform whose module-to-module link is used (default: the processor)

Only platforms that fill a role are built. Electrons of different platforms that
exchange quantum states are joined by a near-field interface coupling
(``interface``; per pair ``interfaces["a+b"]``) with one swap operation each
(TOY rule: a swap counts as one two-qubit operation). The cell routes
memory -> processor -> readout and initialisation -> processor -> memory
through these swaps. Assigning every role to one platform reproduces that
platform's own cell and chip descriptors, so homogeneous and heterogeneous
designs share one search space.

Chip composition of a heterogeneous design (TOY rules, docs/heterogeneous.md):
the processor platform's integration, manufacturing and cost are the base; every
other platform is a separately fabricated part (yields multiply, costs and
powers add); control lines per tile add up; readout scheme from the readout
platform; the coarsest addressing resolution and the fewest spectral slots
apply; module interconnect from the interconnect platform. ``chip`` holds
chip-level design choices (tile size, on-chip electronics, spectral slots).

Combinations that cannot be built in this model are rejected with a reason
(an invalid genome in a search): two host crystals in one chip, a defect deeper
than its interface distance, an interconnect-only platform without a module
link, or a dipolar interface that would couple a neighbouring cell's processor
more than 1/S as strongly as its own (S = ``interface_selectivity``; see
:func:`max_dipolar_interface_distance`).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import replace
from typing import Annotated, Any, Literal

from pydantic import Field, model_validator

from alphaqchip.architectures.base import (
    BuildInfo,
    CommonParams,
    LinkBlock,
    _Params,
    coupling_from_link,
    register_builder,
    two_qubit_op,
)
from alphaqchip.architectures.diamond import DiamondMaterialBlock, diamond_site_materials
from alphaqchip.architectures.fullerene import FullereneSiteBlock, fullerene_site_materials
from alphaqchip.architectures.molecular_spin import MoleculeBlock, molecular_site_materials
from alphaqchip.architectures.sic import SicSiteBlock, sic_site_materials
from alphaqchip.architectures.spin_site import (
    SiteBlock,
    SiteMaterials,
    assemble_candidate,
    site_subsystem,
)
from alphaqchip.candidates.hybrid import merge
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    CouplingMechanism,
    InterconnectKind,
)
from alphaqchip.core.estimate import Estimate, MagneticFieldEstimate, TemperatureEstimate
from alphaqchip.core.models import (
    Candidate,
    Component,
    CostInputs,
    ErrorBudgetInputs,
    IntegrationSpec,
    ManufacturingSpec,
    PartSpec,
    QECSpec,
    QuantumCell,
    ScalingSpec,
)
from alphaqchip.core.provenance import Provenance

BUILDER = "heterogeneous_roles"
CELL_ROLES = ("memory", "processor", "readout", "initialization")


# ------------------------------------------------------------------ platforms
class ChipBlocks(_Params):
    """A platform's own design field, fabrication, cost and scale-out descriptors (from its
    seed)."""

    magnetic_field: MagneticFieldEstimate | None = Field(
        default=None, description="design field; the chip uses the processor's unless set"
    )
    integration: IntegrationSpec = IntegrationSpec()
    manufacturing: ManufacturingSpec = ManufacturingSpec()
    cost_inputs: CostInputs = CostInputs()
    scaling: ScalingSpec = ScalingSpec()


class FullerenePlatform(FullereneSiteBlock, ChipBlocks):
    platform: Literal["endohedral_fullerene"] = "endohedral_fullerene"

    def site_materials(self, *, has_nuclear: bool) -> SiteMaterials:
        return fullerene_site_materials(self, has_nuclear=has_nuclear)

    def host_crystal(self) -> str | None:
        return None

    def depth(self) -> Estimate | None:
        return None


class MolecularPlatform(SiteBlock, ChipBlocks):
    platform: Literal["molecular_spin"] = "molecular_spin"
    molecule: MoleculeBlock

    def site_materials(self, *, has_nuclear: bool) -> SiteMaterials:
        return molecular_site_materials(self.molecule, has_nuclear=has_nuclear)

    def host_crystal(self) -> str | None:
        return None

    def depth(self) -> Estimate | None:
        return None


class SicPlatform(SicSiteBlock, ChipBlocks):
    platform: Literal["sic_defect"] = "sic_defect"

    def site_materials(self, *, has_nuclear: bool) -> SiteMaterials:
        return sic_site_materials(self, has_nuclear=has_nuclear)

    def host_crystal(self) -> str | None:
        return f"{self.polytype}-SiC"

    def depth(self) -> Estimate | None:
        return self.defect.depth_below_surface


class DiamondPlatform(SiteBlock, DiamondMaterialBlock, ChipBlocks):
    platform: Literal["diamond_color_center"] = "diamond_color_center"

    def site_materials(self, *, has_nuclear: bool) -> SiteMaterials:
        return diamond_site_materials(self, has_nuclear=has_nuclear)

    def host_crystal(self) -> str | None:
        return "diamond"

    def depth(self) -> Estimate | None:
        return self.defect.depth_below_surface


Platform = Annotated[
    FullerenePlatform | MolecularPlatform | SicPlatform | DiamondPlatform,
    Field(discriminator="platform"),
]
PLATFORM_FAMILY = {
    "endohedral_fullerene": ArchitectureFamily.ENDOHEDRAL_FULLERENE,
    "molecular_spin": ArchitectureFamily.MOLECULAR_SPIN,
    "sic_defect": ArchitectureFamily.SIC_DEFECT,
    "diamond_color_center": ArchitectureFamily.DIAMOND_COLOR_CENTER,
}
#: single-platform builders whose seed configs can be used as library entries
SEED_BUILDERS = {
    "endohedral_fullerene_site": "endohedral_fullerene",
    "molecular_spin_site": "molecular_spin",
    "sic_defect_site": "sic_defect",
    "diamond_color_center_site": "diamond_color_center",
}
#: operating conditions and QEC belong to the chip, not to a platform
_CHIP_LEVEL = {"temperature", "environment", "error_budget", "qec"}


def _from_seed(entry: Any) -> Any:
    """A full seed config (builder + params) becomes a platform block."""
    if not isinstance(entry, dict) or "builder" not in entry or "params" not in entry:
        return entry
    builder = entry["builder"]
    if builder not in SEED_BUILDERS:
        raise ValueError(
            f"seed builder {builder!r} cannot be a platform; use one of {sorted(SEED_BUILDERS)}"
        )
    site = {k: v for k, v in entry["params"].items() if k not in _CHIP_LEVEL}
    return {"platform": SEED_BUILDERS[builder], **site}


# ---------------------------------------------------------------- parameters
class RoleAssignment(_Params):
    memory: str = Field(description="'<platform>.nuclear' or '<platform>.electron'")
    processor: str = Field(description="platform whose electron is the QEC ancilla")
    readout: str
    initialization: str
    interconnect: str | None = Field(default=None, description="default: the processor")
    coupler: str | None = Field(default=None, description="v1: must be the processor")

    @staticmethod
    def platform(ref: str) -> str:
        return ref.split(".", 1)[0]

    @property
    def memory_carrier(self) -> str:
        return self.memory.split(".", 1)[1] if "." in self.memory else "electron"


class ChipChoices(_Params):
    """Chip-level design choices applied after composition (None: composed value)."""

    cells_per_tile: int | None = Field(default=None, ge=1)
    io_demultiplexing: int | None = Field(
        default=None,
        ge=1,
        description="on-chip (semiconductor) electronics: internal lines per external I/O line",
    )
    spectral_slots: float | None = Field(
        default=None, gt=0, description="resolvable frequencies per spatial channel"
    )


class HeterogeneousParams(_Params):
    temperature: TemperatureEstimate
    magnetic_field: MagneticFieldEstimate | None = Field(
        default=None, description="one field for the chip; default: the processor's design field"
    )
    environment: str = "unspecified"
    error_budget: ErrorBudgetInputs = ErrorBudgetInputs()
    qec: QECSpec = QECSpec()
    platforms: dict[str, Platform]
    roles: RoleAssignment
    interface: LinkBlock = Field(description="default near-field coupling between two platforms")
    interfaces: dict[str, LinkBlock] = Field(
        default_factory=dict, description="per platform pair, key 'a+b' with sorted names"
    )
    chip: ChipChoices = ChipChoices()
    interface_selectivity: float = Field(
        default=10.0,
        gt=1.0,
        description="TOY design margin: intended / unintended dipolar coupling of an interface",
    )

    @model_validator(mode="before")
    @classmethod
    def _seed_entries(cls, data: Any) -> Any:
        if isinstance(data, dict) and isinstance(data.get("platforms"), dict):
            data = {**data, "platforms": {k: _from_seed(v) for k, v in data["platforms"].items()}}
        return data

    @model_validator(mode="after")
    def _check_roles(self) -> HeterogeneousParams:
        r = self.roles
        for role in (*CELL_ROLES, "interconnect", "coupler"):
            ref = getattr(r, role)
            if ref is not None and r.platform(ref) not in self.platforms:
                raise ValueError(
                    f"roles.{role}: unknown platform {r.platform(ref)!r}; "
                    f"known {sorted(self.platforms)}"
                )
        if r.memory_carrier not in ("electron", "nuclear"):
            raise ValueError("roles.memory must end in '.electron' or '.nuclear'")
        memory = self.platforms[r.platform(r.memory)]
        if r.memory_carrier == "nuclear" and (
            memory.nuclear is None or memory.nuclear_drive is None or memory.hyperfine is None
        ):
            raise ValueError(
                f"roles.memory: platform {r.platform(r.memory)!r} has no driven nuclear spin"
            )
        for role in ("processor", "readout", "initialization", "interconnect", "coupler"):
            ref = getattr(r, role)
            if ref is not None and "." in ref and not ref.endswith(".electron"):
                raise ValueError(f"roles.{role} must name a platform (its electron is used)")
        processor = r.platform(r.processor)
        if r.coupler is not None and r.platform(r.coupler) != processor:
            raise ValueError("roles.coupler must be the processor platform (v1)")
        if self.platforms[processor].link is None:
            raise ValueError(f"processor platform {processor!r} has no inter-cell 'link'")
        if self.magnetic_field is None and self.platforms[processor].magnetic_field is None:
            raise ValueError("no magnetic field: set params.magnetic_field or the processor's")
        for key, link in (("interface", self.interface), *self.interfaces.items()):
            if link.mechanism is CouplingMechanism.OPTICAL:
                raise ValueError(f"{key}: platform interfaces are near-field couplings (v1)")
        for pair in self.interfaces:
            names = pair.split("+")
            if len(names) != 2 or names != sorted(names) or set(names) - set(self.platforms):
                raise ValueError(f"interfaces[{pair!r}]: expected 'a+b' with sorted known names")
        return self

    def interface_for(self, a: str, b: str) -> LinkBlock:
        return self.interfaces.get("+".join(sorted((a, b))), self.interface)

    def active_platforms(self) -> list[str]:
        """Platforms that fill a role, processor first."""
        r = self.roles
        refs = (r.processor, r.memory, r.readout, r.initialization, r.interconnect or r.processor)
        return list(dict.fromkeys(r.platform(ref) for ref in refs))


def role_summary(roles: RoleAssignment) -> str:
    """Compact name, e.g. 'proc molecule | mem molecule.n | read+init+link sic'."""
    p = roles.platform
    proc = p(roles.processor)
    mem = f"{p(roles.memory)}.{roles.memory_carrier[0]}"
    others = {
        "read": p(roles.readout),
        "init": p(roles.initialization),
        "link": p(roles.interconnect or roles.processor),
    }
    groups: dict[str, list[str]] = {}
    for role, key in others.items():
        if key != proc:
            groups.setdefault(key, []).append(role)
    if not groups and p(roles.memory) == proc:
        return f"{proc} only | mem {mem}"
    return " | ".join(
        [f"proc {proc}", f"mem {mem}", *(f"{'+'.join(r)} {k}" for k, r in groups.items())]
    )


# ------------------------------------------------------------------ validity
def _central(est: Estimate | None, unit: str) -> float | None:
    return None if est is None else est.magnitude(unit)


def check_compatibility(params: HeterogeneousParams, pitch: Estimate | None) -> None:
    """Reject combinations this model cannot build (raises ValueError with the reason)."""
    active = params.active_platforms()
    crystals = sorted({c for k in active if (c := params.platforms[k].host_crystal())})
    if len(crystals) > 1:
        raise ValueError(
            f"platforms in different host crystals {crystals} cannot share near-field "
            "interfaces (v1)"
        )
    processor = active[0]
    link = params.roles.platform(params.roles.interconnect or params.roles.processor)
    cell = {params.roles.platform(getattr(params.roles, role)) for role in CELL_ROLES}
    if (
        link not in cell
        and params.platforms[link].scaling.module.interconnect is InterconnectKind.NONE
    ):
        raise ValueError(f"interconnect-only platform {link} provides no module-to-module link")
    a = _central(pitch, "m")
    s = params.interface_selectivity
    for other in active[1:]:
        interface = params.interface_for(other, processor)
        r = _central(interface.distance, "m")
        if r is None:
            continue
        for key in (other, processor):
            depth = _central(params.platforms[key].depth(), "m")
            if depth is not None and depth > r:
                raise ValueError(
                    f"{key} defect {depth * 1e9:.3g} nm below the surface cannot take part in "
                    f"the {r * 1e9:.3g} nm {other}-{processor} interface"
                )
        dipolar = interface.mechanism is CouplingMechanism.MAGNETIC_DIPOLAR
        if dipolar and a is not None and r > (r_max := max_dipolar_interface_distance(a, s)):
            raise ValueError(
                f"{other}-{processor} interface at {r * 1e9:.3g} nm couples a neighbouring "
                f"processor (pitch {a * 1e9:.3g} nm) more than 1/{s:g} as strongly as its own; "
                f"needs r <= {r_max * 1e9:.3g} nm"
            )


def max_dipolar_interface_distance(pitch: float, selectivity: float) -> float:
    """Largest interface distance at which a dipolar interface couples its own processor
    ``selectivity`` times more strongly than the nearest neighbouring processor.

    The best placement is directly above or below the own processor: a neighbour at
    the pitch ``a`` is then at sqrt(a**2 + r**2). With couplings ~ d**-3 (angular factors
    ignored), (sqrt(a**2 + r**2) / r)**3 >= S  <=>  r <= a / sqrt(S**(2/3) - 1).
    Same unit as ``pitch``.
    """
    return pitch / math.sqrt(selectivity ** (2.0 / 3.0) - 1.0)


# --------------------------------------------------------------- composition
def _extreme(estimates: Sequence[Estimate | None], unit: str, *, largest: bool) -> Estimate | None:
    given = [e for e in estimates if e is not None]
    if not given:
        return None
    return (max if largest else min)(given, key=lambda e: e.magnitude(unit))


def compose_scaling(params: HeterogeneousParams, active: list[str]) -> ScalingSpec:
    r = params.roles
    blocks = {k: params.platforms[k].scaling for k in active}
    base = blocks[active[0]]
    addressing, module, calibration, notes = (
        base.addressing,
        base.module,
        base.calibration,
        base.notes,
    )
    if len(active) > 1:
        controls = sorted({b.addressing.control.value for b in blocks.values()})
        if len(controls) > 1:
            raise ValueError(
                f"platforms {active} use different control schemes {controls}; "
                "v1 composes one scheme per tile"
            )
        read = blocks[r.platform(r.readout)].addressing
        lines = sum(b.addressing.control_lines_per_cell for b in blocks.values())
        resolution = [b.addressing.min_spatial_pitch for b in blocks.values()]
        slots = [b.addressing.spectral_slots for b in blocks.values()]
        addressing = addressing.model_copy(
            update={
                "control_lines_per_cell": lines,
                "readout": read.readout,
                "readout_multiplexing": read.readout_multiplexing,
                "min_spatial_pitch": _extreme(resolution, "m", largest=True),
                "spectral_slots": _extreme(slots, "", largest=False),
            }
        )
        link = blocks[r.platform(r.interconnect or r.processor)].module
        module = module.model_copy(
            update={"interconnect": link.interconnect, "link_error": link.link_error}
        )
        per_cell = sum(b.calibration.parameters_per_cell for b in blocks.values())
        calibration = calibration.model_copy(update={"parameters_per_cell": per_cell})
        notes = (
            f"TOY composition of {', '.join(active)}: control lines add, readout scheme of the "
            "readout platform, coarsest resolution, fewest spectral slots, module link of the "
            "interconnect platform"
        )
    chip = params.chip
    if chip.io_demultiplexing is not None:
        addressing = addressing.model_copy(update={"io_demultiplexing": chip.io_demultiplexing})
    if chip.spectral_slots is not None:
        design = Provenance.design("chip.spectral_slots chosen by search/override")
        slots_est = Estimate.exact(chip.spectral_slots, "", design)
        addressing = addressing.model_copy(update={"spectral_slots": slots_est})
    if chip.cells_per_tile is not None:
        module = module.model_copy(update={"cells_per_tile": chip.cells_per_tile})
    return ScalingSpec(
        addressing=addressing,
        crosstalk=base.crosstalk,
        module=module,
        calibration=calibration,
        notes=notes,
    )


def compose_integration(
    params: HeterogeneousParams, active: list[str], pitch: Estimate | None
) -> IntegrationSpec:
    blocks = [params.platforms[k].integration for k in active]
    base = blocks[0]
    update: dict[str, Any] = {"cell_pitch": pitch if pitch is not None else base.cell_pitch}
    if len(active) > 1:
        wiring = "; ".join(dict.fromkeys(b.wiring for b in blocks if b.wiring))
        update.update(
            requires_optical_access=any(b.requires_optical_access for b in blocks),
            requires_microwave_delivery=any(b.requires_microwave_delivery for b in blocks),
            wiring=wiring or None,
            notes=f"TOY composition of {', '.join(active)}; cell pitch = processor link distance",
        )
    return base.model_copy(update=update)


# ------------------------------------------------------------------- builder
def _swap(a: str, b: str) -> str:
    x, y = sorted((a, b))
    return f"swap_{x}_{y}"


@register_builder(
    BUILDER,
    ArchitectureFamily.HETEROGENEOUS,
    HeterogeneousParams,
    "Platforms assigned to memory, processor, readout, initialisation, coupler and "
    "interconnect roles",
)
def build_heterogeneous(params: HeterogeneousParams, info: BuildInfo) -> Candidate:
    r = params.roles
    mem, nuclear = r.platform(r.memory), r.memory_carrier == "nuclear"
    proc, read, init = r.platform(r.processor), r.platform(r.readout), r.platform(r.initialization)
    active = params.active_platforms()
    coupler = params.platforms[proc].link
    assert coupler is not None  # validated
    near_field = coupler.mechanism is not CouplingMechanism.OPTICAL
    pitch = coupler.distance if near_field else None
    check_compatibility(params, pitch)

    subsystems = []
    for key in active:  # declared nuclear spins stay (as in the platform's own seed)
        holds_memory = nuclear and key == mem
        site = params.platforms[key].model_copy(
            update={"data_qubit": "nuclear" if holds_memory else "electron"}
        )
        materials = site.site_materials(has_nuclear=site.nuclear is not None)
        sub, _ = site_subsystem(site, materials, include_link=key == proc)
        subsystems.append(sub.prefixed(key))
    merged = merge(subsystems)

    couplings, operations = list(merged.couplings), list(merged.operations)
    for other in active[1:]:
        x, y = sorted((other, proc))
        coupling_id = f"iface_{x}_{y}"
        link = params.interface_for(x, y)
        couplings.append(coupling_from_link(coupling_id, f"{x}.e", f"{y}.e", link, intercell=False))
        operations.append(
            two_qubit_op(
                _swap(x, y),
                (f"{x}.e", f"{y}.e"),
                coupling_id,
                link,
                intercell=False,
                mechanism="interface swap",
            )
        )

    def op(key: str, name: str) -> str:
        return f"{key}.{name}"

    if mem == proc:
        to_proc: tuple[str, ...] = (op(proc, "cnot_en"),) if nuclear else ()
        load_memory: tuple[str, ...] = (op(proc, "cnot_en"),) * 3 if nuclear else ()
    elif nuclear:
        to_proc = (op(mem, "cnot_en"), _swap(mem, proc))
        load_memory = (_swap(mem, proc), *(op(mem, "cnot_en"),) * 3)
    else:
        to_proc = load_memory = (_swap(mem, proc),)
    entangle = op(proc, "cz_ee" if near_field else "ent_ee")
    if read == proc:
        readout: tuple[str, ...] = (op(proc, "readout_e"),)
    else:
        readout = (_swap(read, proc), op(read, "readout_e"))
    if init == proc:
        initialise: tuple[str, ...] = (op(proc, "init_e"),)
    else:
        initialise = (op(init, "init_e"), _swap(init, proc))
    data, processor = op(mem, "n" if nuclear else "e"), op(proc, "e")
    cell = QuantumCell(
        data_component=data,
        ancilla_component=processor if processor != data else None,
        single_qubit_gate=(op(mem, "x_n" if nuclear else "x_e"),),
        two_qubit_gate=(*to_proc, entangle, *reversed(to_proc)),
        measurement=(*to_proc, *readout),
        reset=(*initialise, *load_memory),
        notes="roles: " + role_summary(r),
    )

    def component_role(comp: Component) -> ComponentRole:
        key = comp.id.split(".", 1)[0]
        if comp.id == data:
            return ComponentRole.NUCLEAR_MEMORY if nuclear else ComponentRole.DATA_QUBIT
        if comp.id != op(key, "e"):
            return comp.role  # spectator nuclear spin of a platform
        if key == proc or (key == init and key != read):
            return ComponentRole.ELECTRON_ANCILLA
        if key == read:
            return ComponentRole.READOUT_UNIT
        return ComponentRole.OPTICAL_EMITTER  # module-interconnect interface only

    components = tuple(c.model_copy(update={"role": component_role(c)}) for c in merged.components)
    merged = replace(
        merged, components=components, couplings=tuple(couplings), operations=tuple(operations)
    )

    base = params.platforms[proc]
    field = params.magnetic_field or base.magnetic_field
    assert field is not None  # validated
    common = CommonParams(
        temperature=params.temperature,
        magnetic_field=field,
        environment=params.environment,
        integration=compose_integration(params, active, pitch),
        manufacturing=base.manufacturing,
        cost_inputs=base.cost_inputs,
        error_budget=params.error_budget,
        qec=params.qec,
        scaling=compose_scaling(params, active),
    )
    family = (
        PLATFORM_FAMILY[base.platform] if len(active) == 1 else ArchitectureFamily.HETEROGENEOUS
    )
    tags = (*info.tags, *(f"platform:{params.platforms[k].platform}" for k in active))
    used = {k: v for k, v in info.config_params.get("platforms", {}).items() if k in active}
    info = replace(  # unused library entries do not change the candidate (id, hash)
        info,
        name=role_summary(r),
        description=info.description or info.name,
        tags=tuple(dict.fromkeys(tags)),
        config_params={**info.config_params, "platforms": used},
    )
    candidate = assemble_candidate(
        common, info, family=family, builder=BUILDER, subsystem=merged, cell=cell
    )
    parts = tuple(
        PartSpec(
            name=key,
            manufacturing=params.platforms[key].manufacturing,
            cost_inputs=params.platforms[key].cost_inputs,
            notes=f"{params.platforms[key].platform} site, one per cell",
        )
        for key in active[1:]
    )
    return candidate.model_copy(update={"parts": parts}) if parts else candidate
