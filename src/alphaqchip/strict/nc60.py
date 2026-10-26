"""Combinations of materials around 15N@C60, built from real data only.

A *combination* places the 15N@C60 molecule in a host and, optionally, next to a
partner spin that has its own initialisation and readout: NV- in diamond, V_Si-
in 4H-SiC, V_B- or a carbon-related defect in hBN, or a photoexcited pentacene
triplet. :func:`build` turns
a :class:`Combination` and the real-data :class:`Library`
(``configs/strict/nc60_library.yaml``) into an ordinary Candidate for the strict
evaluation (:mod:`alphaqchip.strict.evaluate`). Every value comes from the
library or from exact relations; what the library does not know stays absent
and becomes a bound or a requirement there.

Cell designs (one surface-code qubit per cell; ``e`` the N@C60 electron, ``n`` its
15N nucleus, ``p`` the partner spin; primes are the neighbouring cell):

============  ==================================================================
molecule      reference: data n or e, e is the ancilla, CZ e-e', thermal
              initialisation of e, readout of e (never demonstrated: unknown)
mol_proc      data n or e, e is the processor (CZ e-e'); p initialises and/or
              reads out e through a p-e swap (the other by thermal
              initialisation or direct readout of e)
partner_proc  data n or e is a memory; p is the processor (CZ p-p') with its
              initialisation and readout; data reach p through a p-e swap
partner       reference: data in p, CZ p-p', the partner's own routes
============  ==================================================================

Routes: ``init`` and ``readout`` name a measured route of the partner in the
library (NV: ``ssi``/``rti``, ``scc``/``repetitive_13c``), or ``native`` for a
partner route that has not been measured (unknown), ``thermal`` (Boltzmann
initialisation of e) or ``direct`` (readout of e itself, unknown).

Gates: an e-n CNOT is the selective microwave pi pulse and the e -> n transfer
the microwave + rf pulse pair (durations and transfer error: Brown et al. 2011);
a CZ between two electrons is free evolution under their secular dipolar
coupling (1/2J); a swap is three CNOTs: three CZs plus single-qubit pulses.
After a reset swap the partner holds the molecule's old state and is pumped again
(its always-on coupling would shift the molecule by an unknown +-J/2), and a partner
coupled to a molecule dephases it by its own spin flips (telegraph model, partner T1).

Geometry: cells form a square lattice of pitch ``pitch_nm`` in a plane, with the
field along its normal. The partner sits directly below its molecule (field
along the line: dipolar factor 2) at ``partner_distance``: a depth below the
substrate surface plus the molecule's standoff (cage spacing - cage radius:
the van der Waals gap of C60 contacts), a layer index in hBN, or a co-crystal
distance. Couplers link neighbours in the plane (factor 1). A partner must
address its own molecule: its coupling to any other molecule must stay below
1/``selectivity`` of the intended one (a design rule; the residual crosstalk is
part of the unknown crosstalk of the strict evaluation).

Partner qubit: the two lowest levels of an S = 1 partner, from its exact spin
Hamiltonian (D, E, Zeeman) in the field along the normal; the couplings scale with
the change of its spin expectation value between them (1 for an axis along the
field). A defect axis in the layer plane leaves open which of its x, y axes lies
along the normal: the one with the smaller partner-molecule detuning is used. A
strongly coupled nucleus (``line_shift``) moves the partner's line by |A|/2.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Literal

import numpy as np
import yaml
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.architectures.base import nuclear_constant
from alphaqchip.architectures.fullerene import (
    EndohedralSpecies,
    FullereneMaterialBlock,
    fullerene_material,
)
from alphaqchip.candidates import CrystalHostSpec, MoleculeSpec, PointDefectSpec
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    CouplingMechanism,
    DegreeOfFreedom,
    DemonstrationStatus,
    InitializationMechanism,
    OperationKind,
    ReadoutMechanism,
    SourceType,
)
from alphaqchip.core.estimate import Estimate, estimate_context
from alphaqchip.core.models import (
    Candidate,
    CoherenceProperties,
    Component,
    Coupling,
    OperatingConditions,
    Operation,
    QuantumCell,
    SpinProperties,
    TemperatureScaling,
    make_candidate_id,
)
from alphaqchip.core.provenance import Provenance
from alphaqchip.device.coupling import dipolar_coupling_ee
from alphaqchip.materials.isotopes import ISOTOPE_REFERENCE, isotope
from alphaqchip.spin.hamiltonian import MU_B_OVER_H, spin_operators
from alphaqchip.strict.inputs import TRANSFERRED_FROM

ROOT = Path(__file__).resolve().parents[3]
LIBRARY_PATH = ROOT / "configs" / "strict" / "nc60_library.yaml"
BUILDER = "strict_nc60_combination"

#: A library value without a stated source is never trusted: it parses as heuristic,
#: which the strict evaluation treats as unknown.
NO_SOURCE = Provenance(source_type=SourceType.HEURISTIC, notes="no source given in the library")

Design = Literal["molecule", "mol_proc", "partner_proc", "partner"]
DESIGNS: tuple[Design, ...] = ("molecule", "mol_proc", "partner_proc", "partner")
NATIVE = "native"  # a partner route that has not been measured


# ------------------------------------------------------------------ library
class _Lib(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")


class MultipletRelaxation(_Lib):
    """Measured coherence ratios of an S > 1/2 electron (they constrain its jump statistics,
    :class:`alphaqchip.spin.device_sim.NC60Relaxation`)."""

    inner_T2_over_T1: Estimate  # T2 of the central (+1/2 <-> -1/2) coherence over T1
    outer_over_inner_T2: Estimate  # T2 of the outer coherences over the central one


class ElectronData(_Lib):
    spin: float
    g_iso: Estimate
    max_operating_temperature: Estimate | None = None
    static_zfs: Estimate | None = Field(
        default=None,
        description="static axial zero-field splitting D' of the electron in its host (what "
        "separates the Delta mS = 1 lines of an S > 1/2 spin); absent: not measured",
    )
    relaxation: MultipletRelaxation | None = None


class MoleculeData(_Lib):
    label: str
    endohedral: EndohedralSpecies
    cage_radius: Estimate
    electron: ElectronData
    hyperfine: Estimate
    electron_rabi: Estimate
    electron_control_error: Estimate | None = None
    nuclear_rabi: Estimate
    nuclear_control_error: Estimate | None = None
    selective_pulse_duration: Estimate
    selective_pulse_control_error: Estimate | None = None
    transfer_duration: Estimate
    transfer_control_error: Estimate | None = None
    coupler_detuning: Estimate | None = None


class HostData(_Lib):
    label: str
    reference_temperature: Estimate
    T1: Estimate
    T2_hahn: Estimate
    orbach_gap: Estimate
    cage_spacing: Estimate
    T2_bath_limit: Estimate | None = None
    combine_bath: bool = Field(
        default=False,
        description="T2 = (1/T2_hahn + 1/T2_bath_limit)^-1: the measured T2 comes from a "
        "nuclear-spin-free solvent and this host adds its own nuclear bath (CCE)",
    )
    source: dict[str, Any] = Field(default_factory=dict, description="database record")


class RouteData(_Lib):
    label: str
    error: Estimate | None = None
    duration: Estimate | None = None


class GeometryData(_Lib):
    kind: Literal["depth", "layers", "distance"]
    min_nm: float = 0.0
    max_nm: float = 0.0
    layer_spacing: Estimate | None = None
    max_layers: int = 1
    surface_layer: Estimate | None = Field(
        default=None,
        description="passivating layer between the substrate surface and the molecule (depth "
        "geometry): the molecule sits on top of it, this much further from the partner",
    )


class PartnerData(_Lib):
    label: str
    substrate: str
    spin: float
    g_iso: Estimate | None = None
    zfs_D: Estimate | None = None
    zfs_E: Estimate | None = None
    zfs_axis: Literal["normal", "in_plane"] = Field(
        default="normal",
        description="direction of the defect's zero-field-splitting axis: along the surface "
        "normal (the field) or in the layer plane",
    )
    line_shift: Estimate | None = Field(
        default=None,
        description="shift of the partner's qubit line by a strongly hyperfine-coupled nucleus "
        "(|A|/2): the line sits this far from the bare electron line in either nuclear state",
    )
    geometry: GeometryData
    shallow_coherence_min_depth_nm: float | None = None
    T1: Estimate | None = None
    T2_hahn: Estimate | None = None
    T2_DD: Estimate | None = None
    T2_star: Estimate | None = Field(
        default=None, description="Ramsey T2* (used for gates only when no echo T2 is measured)"
    )
    bulk_T2_hahn: Estimate | None = None
    coupler_detuning: Estimate | None = None
    drive_rabi: Estimate | None = None
    drive_error: Estimate | None = None
    init: dict[str, RouteData] = Field(default_factory=dict)
    readout: dict[str, RouteData] = Field(default_factory=dict)

    def init_routes(self) -> list[str]:
        return sorted(self.init) or [NATIVE]

    def readout_routes(self) -> list[str]:
        return sorted(self.readout) or [NATIVE]


class Library(_Lib):
    molecule: MoleculeData
    hosts: dict[str, HostData]
    partners: dict[str, PartnerData]


def load_library(
    path: str | Path = LIBRARY_PATH, extra_hosts: dict[str, Any] | None = None
) -> Library:
    """The real-data library; ``extra_hosts`` adds hosts (e.g. from the database screen)."""
    raw = yaml.safe_load(Path(path).read_text())
    if extra_hosts:
        raw = {**raw, "hosts": {**raw["hosts"], **extra_hosts}}
    return Library.model_validate(raw, context=estimate_context(NO_SOURCE))


@lru_cache(maxsize=4)
def default_library() -> Library:
    return load_library()


# -------------------------------------------------------------- combination
class Combination(_Lib):
    """One point of the search space (a genome)."""

    design: Design
    data: Literal["nucleus", "electron"] = "nucleus"
    host: str = "c60_crystal"
    partner: str | None = None
    init: str = "thermal"
    readout: str = "direct"
    pitch_nm: float = Field(gt=0)
    partner_distance: float | None = Field(
        default=None, description="depth (nm), hBN layer index, or distance (nm), by geometry"
    )
    field_T: float = Field(gt=0)
    temperature_K: float = Field(gt=0)
    selectivity: float = Field(default=10.0, gt=1.0)
    coupler_detuning: Literal["hyperfine", "gradient"] = Field(
        default="hyperfine",
        description="what detunes identical spins in neighbouring cells so that their dipolar "
        "CZ is secular: their own hyperfine lines (measured) or a field gradient (not in the "
        "data: an unknown, reported as a requirement)",
    )

    @property
    def label(self) -> str:
        detune = "" if self.coupler_detuning == "hyperfine" else " | gradient"
        if self.design == "partner":
            return f"partner {self.partner} only | init {self.init} | read {self.readout}{detune}"
        parts = [self.design, f"data {self.data}"]
        if self.partner:
            parts.append(str(self.partner))
        parts += [self.host, f"init {self.init}", f"read {self.readout}"]
        return " | ".join(parts) + detune


class CombinationError(ValueError):
    """The combination cannot be built (an invalid genome, with the reason)."""


def _design(notes: str) -> Provenance:
    return Provenance.design(notes)


def _derived(notes: str, *refs: str) -> Provenance:
    reference = "; ".join(r for r in refs if r) or None
    return Provenance(source_type=SourceType.DERIVED, notes=notes, reference=reference)


def with_transfer(est: Estimate | None, note: str) -> Estimate | None:
    """Mark a measured value as used under other conditions (strict status 'transferred')."""
    if est is None:
        return None
    prov = est.provenance
    if prov.source_type not in (SourceType.EXPERIMENT, SourceType.LITERATURE):
        return est
    previous = prov.conditions.get(TRANSFERRED_FROM)
    text = note if previous is None else f"{previous}; {note}"
    conditions = {**prov.conditions, TRANSFERRED_FROM: text}
    return est.model_copy(update={"provenance": prov.model_copy(update={"conditions": conditions})})


def molecule_standoff_nm(lib: Library, host: HostData) -> float:
    """Height of the N@C60 centre above a flat substrate: cage radius plus the van der Waals
    gap of C60 contacts (spacing - 2 radius), i.e. spacing - radius."""
    return host.cage_spacing.magnitude("nm") - lib.molecule.cage_radius.magnitude("nm")


def partner_distance_nm(combo: Combination, lib: Library) -> float:
    """Partner-molecule distance (nm) for the combination's geometry."""
    if combo.partner is None or combo.partner_distance is None:
        raise CombinationError("a partner design needs 'partner' and 'partner_distance'")
    geo = lib.partners[combo.partner].geometry
    host = lib.hosts[combo.host]
    x = combo.partner_distance
    if geo.kind == "layers":
        k = round(x)
        if not 0 <= k < geo.max_layers or geo.layer_spacing is None:
            raise CombinationError(f"layer index {k} outside 0..{geo.max_layers - 1}")
        return molecule_standoff_nm(lib, host) + k * geo.layer_spacing.magnitude("nm")
    if not geo.min_nm <= x <= geo.max_nm:
        raise CombinationError(f"{geo.kind} {x:g} nm outside [{geo.min_nm:g}, {geo.max_nm:g}]")
    if geo.kind == "depth":
        layer = 0.0 if geo.surface_layer is None else geo.surface_layer.magnitude("nm")
        return x + layer + molecule_standoff_nm(lib, host)
    return x


def selectivity_ratio(
    distance_nm: float,
    pitch_nm: float,
    shells: int = 3,
    delta: tuple[float, float, float] = (0.0, 0.0, 1.0),
) -> float:
    """Largest coupling of a partner to another cell's molecule relative to its own molecule
    directly above it (dipolar couplings secular for the molecules, field along the normal).

    ``delta`` is the change of the partner's spin expectation value between its qubit states
    (lab frame, z along the field): a molecule at r couples by |d_z - 3 (d . r^) r^_z| / r^3.
    Its in-plane part has an unknown azimuth relative to the lattice: the worst is taken."""
    dx, dy, dz = delta
    own = 2.0 * abs(dz) / distance_nm**3  # |d_z - 3 d_z| / r^3, molecule straight above
    perp = math.hypot(dx, dy)
    azimuths = [0.0] if perp < 1e-12 else list(np.linspace(0.0, 2.0 * np.pi, 24, endpoint=False))
    worst = 0.0
    for phi in azimuths:
        ux, uy = perp * math.cos(phi), perp * math.sin(phi)
        for m in range(-shells, shells + 1):
            for n in range(-shells, shells + 1):
                if m == 0 and n == 0:
                    continue
                x, y, z = m * pitch_nm, n * pitch_nm, distance_nm
                d = math.sqrt(x * x + y * y + z * z)
                along = (ux * x + uy * y + dz * z) / d
                worst = max(worst, abs(dz - 3.0 * along * z / d) / d**3)
    return worst / own


def qubit_frequency_hz(spin: float, g: float, zfs_d_hz: float, field_t: float) -> float:
    """Qubit transition frequency with the field along the defect axis (exact for an axial
    zero-field splitting D): S = 1, 0 <-> -1: |D - g muB B / h|; S = 3/2, +3/2 <-> +1/2:
    g muB B / h + 2D (V_Si); N@C60 (D = 0): g muB B / h."""
    zeeman = g * MU_B_OVER_H * field_t
    if spin == 1.0:
        return abs(abs(zfs_d_hz) - zeeman)
    if spin == 1.5:
        return zeeman + 2.0 * zfs_d_hz
    return zeeman


@dataclass(frozen=True)
class PartnerQubit:
    """The partner's qubit in the field along the normal (lab frame: z along the field)."""

    frequency_hz: float
    delta_s: tuple[float, float, float]  # change of <S> between the two qubit states
    orientation: str
    #: the partner's other transitions out of its qubit states: a flip-flop with the molecule
    #: through any of them must be off resonance too (secular rule)
    other_hz: tuple[float, ...] = ()


def partner_qubits(partner: PartnerData, field_t: float) -> list[PartnerQubit]:
    """The partner qubit for each orientation its data allow.

    S = 1 with an axis along the normal and no E: |D - g muB B / h| and (0, 0, 1), as
    :func:`qubit_frequency_hz`. Otherwise (S = 1) the exact eigenstates of
    D (Sz^2 - 2/3) + E (Sx^2 - Sy^2) + g muB B . S / h: the qubit is the two lowest
    levels. An in-plane axis puts the normal along the defect's x or y axis (not in the
    data): both are returned."""
    if partner.g_iso is None:
        raise CombinationError(f"data gap: g factor of {partner.label}")
    g = partner.g_iso.value
    d = 0.0 if partner.zfs_D is None else partner.zfs_D.magnitude("Hz")
    e = 0.0 if partner.zfs_E is None else partner.zfs_E.magnitude("Hz")
    if partner.spin != 1.0 or (partner.zfs_axis == "normal" and e == 0.0):
        f = qubit_frequency_hz(partner.spin, g, d, field_t)
        zeeman = g * MU_B_OVER_H * field_t
        other: tuple[float, ...] = ()
        if partner.spin == 1.0:  # qubit 0 <-> -1; 0 <-> +1 at D + g muB B / h
            other = (abs(d) + zeeman,)
        elif partner.spin == 1.5:  # qubit +3/2 <-> +1/2; +1/2 <-> -1/2 at g muB B / h
            other = (zeeman,)
        return [PartnerQubit(f, (0.0, 0.0, 1.0), "axis along the normal", other)]
    sx, sy, sz = spin_operators(1.0)
    h0 = d * (sz @ sz - (2.0 / 3.0) * np.eye(3)) + e * (sx @ sx - sy @ sy)
    zeeman = g * MU_B_OVER_H * field_t
    # lab (x, y, z) in terms of the defect operators; lab z is the field (the normal)
    frames = (
        {"axis along the normal": (sx, sy, sz)}
        if partner.zfs_axis == "normal"
        else {
            "axis in plane, defect x along the normal": (sz, sy, sx),
            "axis in plane, defect y along the normal": (sz, sx, sy),
        }
    )
    out = []
    for name, (lx, ly, lz) in frames.items():
        w, v = np.linalg.eigh(h0 + zeeman * lz)
        lo, hi = v[:, 0], v[:, 1]
        delta = tuple(
            float(np.real(np.vdot(hi, op @ hi)) - np.real(np.vdot(lo, op @ lo)))
            for op in (lx, ly, lz)
        )
        other = (float(w[2] - w[1]), float(w[2] - w[0]))
        out.append(PartnerQubit(float(w[1] - w[0]), (delta[0], delta[1], delta[2]), name, other))
    return out


def partner_detuning_hz(partner: PartnerData, qubit: PartnerQubit, f_molecule_hz: float) -> float:
    """Smallest detuning between the molecule's line and any partner transition out of the
    partner's qubit states (a flip-flop through any of them breaks the secular CZ); a line
    shift |A|/2 counts in its less favourable sign."""
    shift = 0.0 if partner.line_shift is None else abs(partner.line_shift.magnitude("Hz"))
    return min(
        abs(f + sign * shift - f_molecule_hz)
        for f in (qubit.frequency_hz, *qubit.other_hz)
        for sign in (1.0, -1.0)
    )


def partner_qubit(combo: Combination, lib: Library) -> PartnerQubit:
    """The partner qubit of a combination: of the orientations the data allow, the one with
    the smallest detuning from the molecule (the conservative choice)."""
    assert combo.partner is not None
    partner = lib.partners[combo.partner]
    f_e = qubit_frequency_hz(0.5, lib.molecule.electron.g_iso.value, 0.0, combo.field_T)
    return min(
        partner_qubits(partner, combo.field_T),
        key=lambda q: (partner_detuning_hz(partner, q, f_e), abs(q.delta_s[2])),
    )


def coupling_summary(combo: Combination, lib: Library | None = None) -> dict[str, float | None]:
    """Coupler and partner couplings of a combination (Hz) and the partner-molecule detuning:
    the numbers behind its gate times and the secular (Ising) approximation."""
    lib = lib or default_library()
    combo = normalise(combo, lib)
    g_e = lib.molecule.electron.g_iso.value
    partner = lib.partners[combo.partner] if combo.partner else None
    g_coupler = (
        g_e
        if combo.design in ("molecule", "mol_proc")
        else (partner.g_iso.value if partner and partner.g_iso else None)
    )
    out: dict[str, float | None] = {
        "J_coupler_hz": None,
        "coupler_detuning_hz": None,
        "gradient_needed_mT_per_nm": None,
        "J_pe_hz": None,
        "detuning_pe_hz": None,
        "partner_delta_sz": None,
    }
    if g_coupler is not None:
        j_c = float(
            abs(dipolar_coupling_ee(combo.pitch_nm * 1e-9, g_coupler, g_coupler, angle_deg=90.0))
        )
        out["J_coupler_hz"] = j_c
        source = lib.molecule if combo.design in ("molecule", "mol_proc") else partner
        detuning = None if source is None else source.coupler_detuning
        if detuning is not None:
            out["coupler_detuning_hz"] = detuning.magnitude("Hz")
        # gradient that would detune neighbours by selectivity x J (field along the normal)
        hz_per_t = g_coupler * MU_B_OVER_H
        out["gradient_needed_mT_per_nm"] = combo.selectivity * j_c / hz_per_t / combo.pitch_nm * 1e3
    if (
        partner is not None
        and partner.g_iso is not None
        and combo.design in ("mol_proc", "partner_proc")
    ):
        r = partner_distance_nm(combo, lib)
        qubit = partner_qubit(combo, lib)
        out["partner_delta_sz"] = abs(qubit.delta_s[2])
        out["J_pe_hz"] = abs(qubit.delta_s[2]) * float(
            abs(dipolar_coupling_ee(r * 1e-9, partner.g_iso.value, g_e, angle_deg=0.0))
        )
        f_e = qubit_frequency_hz(0.5, g_e, 0.0, combo.field_T)
        out["detuning_pe_hz"] = partner_detuning_hz(partner, qubit, f_e)
    return out


def normalise(combo: Combination, lib: Library | None = None) -> Combination:
    """The canonical form of a combination (fields a design does not use are fixed), so
    equivalent genomes share one evaluation; raises CombinationError if not buildable."""
    lib = lib or default_library()
    update: dict[str, Any] = {}
    if combo.design == "molecule":
        update.update(partner=None, init="thermal", readout="direct", partner_distance=None)
    elif combo.partner is None or combo.partner not in lib.partners:
        raise CombinationError(f"design {combo.design} needs a known partner")
    else:
        p = lib.partners[combo.partner]
        init_ok = [*p.init_routes(), *(["thermal"] if combo.design == "mol_proc" else [])]
        read_ok = [*p.readout_routes(), *(["direct"] if combo.design == "mol_proc" else [])]
        if combo.init not in init_ok:
            raise CombinationError(
                f"{combo.partner}: initialisation {combo.init!r} not in {init_ok}"
            )
        if combo.readout not in read_ok:
            raise CombinationError(f"{combo.partner}: readout {combo.readout!r} not in {read_ok}")
        if combo.design == "mol_proc" and combo.init == "thermal" and combo.readout == "direct":
            raise CombinationError("mol_proc without any partner route is the molecule design")
        if combo.design == "partner":
            update.update(data="electron", host="c60_crystal", partner_distance=None)
        elif p.geometry.kind == "layers" and combo.partner_distance is not None:
            update["partner_distance"] = float(round(combo.partner_distance))
    return combo.model_copy(update=update)


# ------------------------------------------------------------------ builder
@dataclass(frozen=True)
class _Cell:
    single: tuple[str, ...]
    two: tuple[str, ...]
    measurement: tuple[str, ...]
    reset: tuple[str, ...]


def _electron(lib: Library, host: HostData, role: ComponentRole) -> Component:
    mol = lib.molecule
    t2 = host.T2_hahn
    if host.combine_bath and host.T2_bath_limit is not None:
        rate = 1.0 / host.T2_hahn.magnitude("s") + 1.0 / host.T2_bath_limit.magnitude("s")
        t2 = Estimate(
            value=1.0 / rate,
            unit="s",
            provenance=_derived(
                "1/T2 = 1/T2(N@C60 in CS2, 300 K) + 1/T2(nuclear bath of this host, CCE)",
                host.T2_hahn.provenance.reference or "",
                host.T2_bath_limit.provenance.reference or "",
            ),
        )
    coherence = CoherenceProperties(
        reference_temperature=host.reference_temperature,
        T1=host.T1,
        T2_hahn=t2,
        temperature_scaling=TemperatureScaling(
            process="orbach", orbach_gap=host.orbach_gap, T2_tracks_T1=True
        ),
    )
    return Component(
        id="e",
        role=role,
        dof=DegreeOfFreedom.ELECTRON_SPIN,
        label=f"{mol.label} electron spin ({host.label})",
        material="molecule",
        spin=SpinProperties(spin=mol.electron.spin, g_iso=mol.electron.g_iso),
        coherence=coherence,
        max_operating_temperature=mol.electron.max_operating_temperature,
    )


def _nucleus(lib: Library) -> Component:
    sp = lib.molecule.endohedral
    iso = isotope(sp.element, sp.mass_number)
    return Component(
        id="n",
        role=ComponentRole.NUCLEAR_MEMORY,
        dof=DegreeOfFreedom.NUCLEAR_SPIN,
        label=f"{iso.label} nuclear spin",
        material="molecule",
        spin=SpinProperties(
            spin=iso.spin,
            gyromagnetic_ratio=nuclear_constant(iso.gamma_hz_per_t, ISOTOPE_REFERENCE),
        ),
        coherence=None,  # nuclear T1 and intrinsic T2 at room temperature: not measured
    )


def _partner(lib: Library, combo: Combination, role: ComponentRole) -> Component:
    assert combo.partner is not None
    p = lib.partners[combo.partner]
    t1, t2_hahn, t2_dd, t2_star = p.T1, p.T2_hahn, p.T2_DD, p.T2_star
    if combo.design == "partner" and p.bulk_T2_hahn is not None:
        t2_hahn, t2_dd = p.bulk_T2_hahn, None  # deep (bulk) defect, no molecule above it
    elif combo.design != "partner" and p.shallow_coherence_min_depth_nm is not None:
        depth = combo.partner_distance or 0.0
        if depth < p.shallow_coherence_min_depth_nm - 1e-9:
            t1 = t2_hahn = t2_dd = t2_star = None  # shallower than any measurement: unknown
        elif depth > p.shallow_coherence_min_depth_nm + 0.5:
            where = (
                f"measured {p.shallow_coherence_min_depth_nm:g} nm below the surface, "
                f"used {depth:.1f} nm below it (less surface noise)"
            )
            t2_hahn, t2_dd = with_transfer(t2_hahn, where), with_transfer(t2_dd, where)
            t2_star = with_transfer(t2_star, where)
    if abs(combo.temperature_K - 300.0) > 3.0:
        note = f"measured at room temperature, used at {combo.temperature_K:.0f} K"
        t1, t2_hahn, t2_dd, t2_star = (
            with_transfer(x, note) for x in (t1, t2_hahn, t2_dd, t2_star)
        )
    coherence = None
    if any(x is not None for x in (t1, t2_hahn, t2_dd, t2_star)):
        coherence = CoherenceProperties(T1=t1, T2_hahn=t2_hahn, T2_DD=t2_dd, T2_star=t2_star)
    return Component(
        id="p",
        role=role,
        dof=DegreeOfFreedom.ELECTRON_SPIN,
        label=f"{p.label} electron spin",
        material="partner",
        spin=SpinProperties(spin=p.spin, g_iso=p.g_iso, zfs_D=p.zfs_D, zfs_E=p.zfs_E),
        coherence=coherence,
    )


_SUBSTRATES = {
    "nv": ("diamond", {"C": 1.0}),
    "v_si": ("4H-SiC", {"Si": 1.0, "C": 1.0}),
    "v_b_hbn": ("hBN", {"B": 1.0, "N": 1.0}),
    "c_hbn": ("hBN", {"B": 1.0, "N": 1.0}),
    "c_hbn_13c": ("hBN", {"B": 1.0, "N": 1.0}),
    "vv_sic_alkene": ("4H-SiC", {"Si": 1.0, "C": 1.0}),
}


def _materials(lib: Library, combo: Combination, host: HostData) -> dict[str, Any]:
    block = FullereneMaterialBlock(
        endohedral=lib.molecule.endohedral, cage="C60", host_matrix=host.label
    )
    materials: dict[str, Any] = {"molecule": fullerene_material(block)}
    if combo.partner is None:
        return materials
    p = lib.partners[combo.partner]
    if p.geometry.kind == "distance":
        materials["partner"] = MoleculeSpec(
            name=p.label, formula="C22H14", composition={"C": 22.0, "H": 14.0}
        )
        return materials
    name, composition = _SUBSTRATES.get(combo.partner, (p.substrate, {}))
    materials["substrate"] = CrystalHostSpec(name=name, host=name, composition=composition)
    materials["partner"] = PointDefectSpec(
        name=p.label, host="substrate", defect=p.label.split(" in ")[0]
    )
    return materials


def _route(routes: dict[str, RouteData], name: str) -> RouteData | None:
    return routes.get(name)  # None: 'native' (not measured), 'thermal' or 'direct'


def _cell(combo: Combination, nuclear: bool) -> _Cell:
    d = combo.design
    if d == "partner":
        return _Cell(("x_p",), ("cz_pp",), ("readout_p",), ("init_p",))
    if d == "molecule":
        if nuclear:
            return _Cell(
                ("x_n",),
                ("cnot_en", "cz_ee", "cnot_en"),
                ("cnot_en", "readout_e"),
                ("init_e", "transfer_en"),
            )
        return _Cell(("x_e",), ("cz_ee",), ("readout_e",), ("init_e",))
    # after a reset swap the partner holds the molecule's old, random state: it is pumped
    # again, because its coupling would otherwise shift the molecule by an unknown +-J/2
    if d == "mol_proc":
        read = ("readout_e",) if combo.readout == "direct" else ("swap_pe", "readout_p")
        init = ("init_e",) if combo.init == "thermal" else ("init_p", "swap_pe", "init_p")
        if nuclear:
            return _Cell(
                ("x_n",),
                ("cnot_en", "cz_ee", "cnot_en"),
                ("cnot_en", *read),
                (*init, "transfer_en"),
            )
        return _Cell(("x_e",), ("cz_ee",), read, init)
    if nuclear:  # partner processor, nuclear memory
        return _Cell(
            ("x_n",),
            ("cnot_en", "swap_pe", "cz_pp", "swap_pe", "cnot_en"),
            ("cnot_en", "swap_pe", "readout_p"),
            ("init_p", "swap_pe", "init_p", "transfer_en"),
        )
    return _Cell(
        ("x_e",),
        ("swap_pe", "cz_pp", "swap_pe"),
        ("swap_pe", "readout_p"),
        ("init_p", "swap_pe", "init_p"),
    )


def _check_coupler_detuning(
    combo: Combination, lib: Library, couplings_hz: dict[str, float | None]
) -> None:
    """Identical spins in neighbouring cells need a frequency difference >> their coupling
    for a CZ by free evolution; with 'hyperfine' only a measured hyperfine detuning counts."""
    molecule_coupler = combo.design in ("molecule", "mol_proc")
    if molecule_coupler and combo.data == "nucleus":
        raise CombinationError(
            "the 15N spins hold the data, so neighbouring molecules have no fixed hyperfine "
            "detuning (their CZ needs a field gradient)"
        )
    detuning, j_c = couplings_hz["coupler_detuning_hz"], couplings_hz["J_coupler_hz"]
    if detuning is None:
        raise CombinationError(
            f"no measured detuning between neighbouring {combo.partner} spins "
            "(their CZ needs a field gradient)"
        )
    assert j_c is not None
    if detuning < combo.selectivity * j_c:
        raise CombinationError(
            f"neighbouring spins coupled by {j_c / 1e6:.3g} MHz at pitch {combo.pitch_nm:.3g} nm "
            f"but detuned by only {detuning / 1e6:.3g} MHz (hyperfine): the CZ is not secular "
            f"(needs <= 1/{combo.selectivity:g})"
        )


def _pi_time(rabi: Estimate | None) -> float | None:
    return None if rabi is None else 1.0 / (2.0 * rabi.magnitude("Hz"))


def _swap_ops(
    lib: Library, partner: PartnerData, r_pe_nm: float, j: float, delta_sz: float = 1.0
) -> list[Operation]:
    """A p-e swap as three CNOTs: three CZs under the secular dipolar coupling ``j`` (Hz) and
    three single-qubit pulses on each spin. The swap's duration covers all of them, so both
    spins decohere over the whole swap; the pulses' own (measured) control errors compose into
    it through zero-duration pulse operations."""
    mol = lib.molecule
    assert partner.g_iso is not None
    t_cz = 1.0 / (2.0 * j)
    t_e = _pi_time(mol.electron_rabi)
    t_p = _pi_time(partner.drive_rabi)
    assert t_e is not None
    total = 3.0 * t_cz + 3.0 * t_e + (3.0 * t_p if t_p is not None else 0.0)
    refs = [mol.electron_rabi.provenance.reference or ""]
    if partner.drive_rabi is not None:
        refs.append(partner.drive_rabi.provenance.reference or "")
    scaled = (
        ""
        if abs(delta_sz - 1.0) < 1e-6
        else f", x {delta_sz:.3f} (partner <Sz> change between its qubit states)"
    )
    notes = (
        f"3 CZ (1/2J, J = {j / 1e6:.4g} MHz: secular dipolar coupling at {r_pe_nm:.3f} nm, "
        f"field along the line, measured g factors{scaled}) + 3 pi pulses on each spin"
        + ("" if t_p is not None else "; partner pulse time unknown (in operation pulse_p)")
    )
    inside = Provenance.design("pulse time counted in the swap duration")
    pulse_p_duration = None if t_p is None else Estimate.exact(0.0, "s", inside)
    return [
        Operation(
            name="pulse_e",
            kind=OperationKind.GATE_1Q,
            targets=("e",),
            mechanism="microwave pulse inside a swap",
            duration=Estimate.exact(0.0, "s", inside),
            control_error=mol.electron_control_error,
            demonstration=DemonstrationStatus.DEMONSTRATED_ENSEMBLE,
        ),
        Operation(
            name="pulse_p",
            kind=OperationKind.GATE_1Q,
            targets=("p",),
            mechanism="partner pulse inside a swap",
            rabi_frequency=partner.drive_rabi,
            duration=pulse_p_duration,
            error=partner.drive_error,
            demonstration=DemonstrationStatus.DEMONSTRATED_SINGLE
            if partner.drive_error is not None
            else DemonstrationStatus.HYPOTHETICAL,
        ),
        Operation(
            name="swap_pe",
            kind=OperationKind.GATE_2Q,
            targets=("p", "e"),
            coupling="pe",
            mechanism="three CNOTs: three dipolar CZs and single-qubit pulses",
            duration=Estimate.exact(total, "s", _derived(notes, *refs)),
            source_operations=("pulse_e",) * 3 + ("pulse_p",) * 3,
        ),
    ]


def _demonstration(route: RouteData | None) -> DemonstrationStatus:
    if route is not None and route.error is not None:
        return DemonstrationStatus.DEMONSTRATED_SINGLE
    return DemonstrationStatus.HYPOTHETICAL


def build(combo: Combination, lib: Library | None = None) -> Candidate:
    """The Candidate of one combination (raises :class:`CombinationError` if not buildable)."""
    lib = lib or default_library()
    combo = normalise(combo, lib)
    if combo.host not in lib.hosts:
        raise CombinationError(f"unknown host {combo.host!r}")
    mol, host = lib.molecule, lib.hosts[combo.host]
    partner = lib.partners[combo.partner] if combo.partner else None
    if partner is not None and partner.g_iso is None:
        raise CombinationError(
            f"data gap: g factor of {partner.label} not in the cited sources "
            "(needed for its Zeeman term and dipolar couplings)"
        )
    if (
        partner is not None
        and partner.zfs_axis == "in_plane"
        and combo.design in ("partner_proc", "partner")
    ):
        raise CombinationError(
            f"{partner.label}: partner-partner CZ with an in-plane defect axis is not modelled "
            "(its coupling depends on the unknown in-plane orientation)"
        )
    spacing = host.cage_spacing.magnitude("nm")
    if combo.design != "partner" and combo.pitch_nm < spacing - 1e-9:
        raise CombinationError(
            f"pitch {combo.pitch_nm:.3g} nm below the cage spacing {spacing:.3g} nm"
        )
    r_pe = None
    if combo.design in ("mol_proc", "partner_proc"):
        r_pe = partner_distance_nm(combo, lib)
        ratio = selectivity_ratio(r_pe, combo.pitch_nm, delta=partner_qubit(combo, lib).delta_s)
        if ratio > 1.0 / combo.selectivity:
            raise CombinationError(
                f"partner {r_pe:.2f} nm from its molecule couples to another molecule "
                f"{ratio:.2f} as strongly at pitch {combo.pitch_nm:.2f} nm "
                f"(design rule <= 1/{combo.selectivity:g})"
            )
    couplings_hz = coupling_summary(combo, lib)
    if combo.coupler_detuning == "hyperfine":
        _check_coupler_detuning(combo, lib, couplings_hz)
    if r_pe is not None:
        j_pe, detuning = couplings_hz["J_pe_hz"], couplings_hz["detuning_pe_hz"]
        if j_pe is not None and detuning is not None and detuning < combo.selectivity * j_pe:
            raise CombinationError(
                f"partner and molecule detuned by {detuning / 1e6:.4g} MHz at "
                f"{combo.field_T:.3g} T, less than {combo.selectivity:g} x their coupling "
                f"{j_pe / 1e6:.4g} MHz: the secular (CZ) approximation fails"
            )
    nuclear = combo.data == "nucleus" and combo.design != "partner"
    data_comp = "p" if combo.design == "partner" else ("n" if nuclear else "e")
    ancilla = {"molecule": "e", "mol_proc": "e", "partner_proc": "p", "partner": None}[combo.design]
    if ancilla == "e" and not nuclear:
        ancilla = None

    components: list[Component] = []
    if combo.design != "partner":
        role = ComponentRole.DATA_QUBIT if data_comp == "e" else ComponentRole.ELECTRON_ANCILLA
        components.append(_electron(lib, host, role))
        if nuclear:
            components.append(_nucleus(lib))
    if partner is not None:
        p_role = {
            "mol_proc": ComponentRole.READOUT_UNIT,
            "partner_proc": ComponentRole.ELECTRON_ANCILLA,
            "partner": ComponentRole.DATA_QUBIT,
        }[combo.design]
        components.append(_partner(lib, combo, p_role))

    pitch = Estimate.exact(combo.pitch_nm, "nm", _design("cell pitch (search variable)"))
    couplings: list[Coupling] = []
    if nuclear:
        couplings.append(
            Coupling(
                id="hf",
                source="e",
                target="n",
                mechanism=CouplingMechanism.HYPERFINE,
                strength=mol.hyperfine,
            )
        )
    coupler = "e" if combo.design in ("molecule", "mol_proc") else "p"
    couplings.append(
        Coupling(
            id="link",
            source=coupler,
            target=coupler,
            mechanism=CouplingMechanism.MAGNETIC_DIPOLAR,
            intercell=True,
            distance=pitch,
            angle_to_field_deg=90.0,
        )
    )
    if combo.design == "partner_proc" and not nuclear:
        # the data electrons of neighbouring cells still couple (no gates use it)
        couplings.append(
            Coupling(
                id="nb_ee",
                source="e",
                target="e",
                mechanism=CouplingMechanism.MAGNETIC_DIPOLAR,
                intercell=True,
                distance=pitch,
                angle_to_field_deg=90.0,
                used_for_gates=False,
            )
        )
    if r_pe is not None:
        assert partner is not None
        kind = partner.geometry.kind
        notes = (
            "partner-molecule distance: co-crystal distance (search variable)"
            if kind == "distance"
            else f"partner-molecule distance: {kind} {combo.partner_distance:g} (search variable) "
            "plus the N@C60 standoff (cage spacing - cage radius, database structure)"
        )
        j_pe = couplings_hz["J_pe_hz"]
        assert j_pe is not None
        refs = [lib.molecule.electron.g_iso.provenance.reference or ""]
        if partner.g_iso is not None:
            refs.append(partner.g_iso.provenance.reference or "")
        couplings.append(
            Coupling(
                id="pe",
                source="p",
                target="e",
                mechanism=CouplingMechanism.MAGNETIC_DIPOLAR,
                strength=Estimate.exact(
                    j_pe,
                    "Hz",
                    _derived(
                        f"secular dipolar coupling at {r_pe:.3f} nm, field along the line, "
                        "measured g factors"
                        + (
                            ""
                            if couplings_hz["partner_delta_sz"] in (None, 1.0)
                            else f", x {couplings_hz['partner_delta_sz']:.3f} (partner <Sz> "
                            "change between its qubit states, exact spin Hamiltonian)"
                        ),
                        *refs,
                    ),
                ),
                distance=Estimate.exact(r_pe, "nm", _design(notes)),
                angle_to_field_deg=0.0,
            )
        )

    ops: list[Operation] = []
    ensemble = DemonstrationStatus.DEMONSTRATED_ENSEMBLE
    ops.append(
        Operation(
            name=f"cz_{coupler}{coupler}",
            kind=OperationKind.GATE_2Q,
            targets=(coupler, coupler),
            coupling="link",
            intercell=True,
            mechanism="dipolar free evolution",
        )
    )
    if combo.design != "partner":
        ops.append(
            Operation(
                name="x_e",
                kind=OperationKind.GATE_1Q,
                targets=("e",),
                mechanism="microwave",
                rabi_frequency=mol.electron_rabi,
                control_error=mol.electron_control_error,
                demonstration=ensemble,
            )
        )
    if nuclear:
        ops += [
            Operation(
                name="x_n",
                kind=OperationKind.GATE_1Q,
                targets=("n",),
                mechanism="rf",
                rabi_frequency=mol.nuclear_rabi,
                control_error=mol.nuclear_control_error,
                demonstration=ensemble,
            ),
            Operation(
                name="cnot_en",
                kind=OperationKind.GATE_2Q,
                targets=("e", "n"),
                coupling="hf",
                mechanism="selective microwave pi pulse",
                duration=mol.selective_pulse_duration,
                control_error=mol.selective_pulse_control_error,
                demonstration=ensemble,
            ),
            Operation(
                name="transfer_en",
                kind=OperationKind.GATE_2Q,
                targets=("e", "n"),
                coupling="hf",
                mechanism="selective microwave + rf pi pulses",
                duration=mol.transfer_duration,
                control_error=mol.transfer_control_error,
                demonstration=ensemble,
            ),
        ]
    cell = _cell(combo, nuclear)
    used = {*cell.single, *cell.two, *cell.measurement, *cell.reset}
    if "init_e" in used:
        ops.append(
            Operation(
                name="init_e",
                kind=OperationKind.INITIALIZATION,
                targets=("e",),
                mechanism="thermal",
                initialization=InitializationMechanism.THERMAL,
                demonstration=ensemble,
            )
        )
    if "readout_e" in used:
        ops.append(
            Operation(
                name="readout_e",
                kind=OperationKind.READOUT,
                targets=("e",),
                mechanism="single-molecule spin readout (never demonstrated)",
                readout=ReadoutMechanism.NONE,
                single_shot=True,
                qnd=False,
                demonstration=DemonstrationStatus.HYPOTHETICAL,
            )
        )
    if partner is not None:
        ops.append(
            Operation(
                name="x_p",
                kind=OperationKind.GATE_1Q,
                targets=("p",),
                mechanism="microwave",
                rabi_frequency=partner.drive_rabi,
                error=partner.drive_error,
                demonstration=DemonstrationStatus.DEMONSTRATED_SINGLE
                if partner.drive_error is not None
                else DemonstrationStatus.HYPOTHETICAL,
            )
        )
        if "init_p" in used:
            route = _route(partner.init, combo.init)
            ops.append(
                Operation(
                    name="init_p",
                    kind=OperationKind.INITIALIZATION,
                    targets=("p",),
                    mechanism=route.label if route else "optical pumping (not measured)",
                    initialization=InitializationMechanism.OPTICAL_PUMPING,
                    error=None if route is None else route.error,
                    duration=None if route is None else route.duration,
                    demonstration=_demonstration(route),
                )
            )
        if "readout_p" in used:
            route = _route(partner.readout, combo.readout)
            mechanism = {
                "scc": ReadoutMechanism.SPIN_TO_CHARGE,
                "repetitive_13c": ReadoutMechanism.NUCLEAR_ASSISTED_REPETITIVE,
            }.get(combo.readout, ReadoutMechanism.OPTICAL_FLUORESCENCE)
            ops.append(
                Operation(
                    name="readout_p",
                    kind=OperationKind.READOUT,
                    targets=("p",),
                    mechanism=route.label if route else "single-spin readout (not measured)",
                    readout=mechanism,
                    single_shot=True,
                    qnd=False,
                    error=None if route is None else route.error,
                    duration=None if route is None else route.duration,
                    demonstration=_demonstration(route),
                )
            )
        if r_pe is not None:
            j_pe, dsz = couplings_hz["J_pe_hz"], couplings_hz["partner_delta_sz"]
            assert j_pe is not None
            assert dsz is not None
            ops += _swap_ops(lib, partner, r_pe, j_pe, dsz)

    conditions = OperatingConditions(
        temperature=Estimate.exact(
            combo.temperature_K, "K", _design("operating temperature (search variable)")
        ),
        magnetic_field=Estimate.exact(
            combo.field_T, "T", _design("field along the surface normal (search variable)")
        ),
        environment=host.label + (f"; {partner.substrate}" if partner else ""),
    )
    if partner is None:
        family = ArchitectureFamily.ENDOHEDRAL_FULLERENE
    elif combo.design == "partner":
        family = {
            "nv": ArchitectureFamily.DIAMOND_COLOR_CENTER,
            "v_si": ArchitectureFamily.SIC_DEFECT,
        }.get(combo.partner or "", ArchitectureFamily.OTHER)
    else:
        family = ArchitectureFamily.HETEROGENEOUS
    payload = combo.model_dump(mode="json")
    return Candidate(
        id=make_candidate_id(family, {"builder": BUILDER, "params": payload}),
        name=combo.label,
        family=family,
        description="strict N@C60 combination (real data only)",
        builder=BUILDER,
        builder_params=payload,
        conditions=conditions,
        materials=_materials(lib, combo, host),
        components=tuple(components),
        couplings=tuple(couplings),
        operations=tuple(ops),
        cell=QuantumCell(
            data_component=data_comp,
            ancilla_component=ancilla,
            single_qubit_gate=cell.single,
            two_qubit_gate=cell.two,
            measurement=cell.measurement,
            reset=cell.reset,
            notes=combo.label,
        ),
        tags=("strict", "nc60_combination", f"design:{combo.design}"),
    )
