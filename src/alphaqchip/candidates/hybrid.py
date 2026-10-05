"""Composition of heterogeneous subsystems into one hybrid architecture.

Example target: a fullerene nuclear memory (15N@C60) coupled to a SiC
electron/optical interface. Each part is first described as a
:class:`Subsystem` (materials, components, couplings, operations). Subsystems
are namespaced with a prefix (``f.e``, ``v.e``), merged with collision checks,
and then joined by explicit interface couplings and operations.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from alphaqchip.candidates import MaterialSpec, PointDefectSpec
from alphaqchip.core.models import (
    Candidate,
    CoherenceProperties,
    Component,
    Coupling,
    OperatingConditions,
    Operation,
)


class HybridCompatibilityError(ValueError):
    """Raised when subsystems cannot share one set of operating conditions or identifiers."""


@dataclass(frozen=True)
class Subsystem:
    materials: dict[str, MaterialSpec]
    components: tuple[Component, ...]
    couplings: tuple[Coupling, ...] = ()
    operations: tuple[Operation, ...] = ()

    def prefixed(self, prefix: str) -> Subsystem:
        """Namespace every identifier (and internal reference) with ``prefix.``."""

        def p(name: str) -> str:
            return f"{prefix}.{name}"

        materials: dict[str, MaterialSpec] = {}
        for key, mat in self.materials.items():
            if isinstance(mat, PointDefectSpec) and mat.host in self.materials:
                mat = mat.model_copy(update={"host": p(mat.host)})
            materials[p(key)] = mat

        def coherence(comp: Component) -> CoherenceProperties | None:
            coh = comp.coherence  # the spin bath may name another material of the subsystem
            if coh is None or coh.bath is None or coh.bath.material not in self.materials:
                return coh
            bath = coh.bath.model_copy(update={"material": p(coh.bath.material)})
            return coh.model_copy(update={"bath": bath})

        components = tuple(
            c.model_copy(
                update={"id": p(c.id), "material": p(c.material), "coherence": coherence(c)}
            )
            for c in self.components
        )
        couplings = tuple(
            c.model_copy(update={"id": p(c.id), "source": p(c.source), "target": p(c.target)})
            for c in self.couplings
        )
        operations = tuple(
            o.model_copy(
                update={
                    "name": p(o.name),
                    "targets": tuple(p(t) for t in o.targets),
                    "coupling": None if o.coupling is None else p(o.coupling),
                    "source_operations": tuple(p(s) for s in o.source_operations),
                }
            )
            for o in self.operations
        )
        return Subsystem(materials, components, couplings, operations)


def op_name(prefix: str, name: str) -> str:
    """Name of operation ``name`` after :meth:`Subsystem.prefixed`."""
    return f"{prefix}.{name}"


def subsystem_of(candidate: Candidate) -> Subsystem:
    return Subsystem(
        dict(candidate.materials), candidate.components, candidate.couplings, candidate.operations
    )


def merge(subsystems: Sequence[Subsystem]) -> Subsystem:
    materials: dict[str, MaterialSpec] = {}
    components: list[Component] = []
    couplings: list[Coupling] = []
    operations: list[Operation] = []
    for sub in subsystems:
        for key, mat in sub.materials.items():
            if key in materials:
                raise HybridCompatibilityError(f"material key collision: {key!r}")
            materials[key] = mat
        components.extend(sub.components)
        couplings.extend(sub.couplings)
        operations.extend(sub.operations)
    for what, ids in (
        ("component", [c.id for c in components]),
        ("coupling", [c.id for c in couplings]),
        ("operation", [o.name for o in operations]),
    ):
        dupes = {i for i in ids if ids.count(i) > 1}
        if dupes:
            raise HybridCompatibilityError(f"{what} id collision: {sorted(dupes)}")
    return Subsystem(materials, tuple(components), tuple(couplings), tuple(operations))


def check_compatible_conditions(
    a: OperatingConditions, b: OperatingConditions, rtol: float = 1e-6
) -> None:
    """Subsystems sharing one cell must agree on magnetic field and scenario temperature."""
    for label, ea, eb, unit in (
        ("magnetic field", a.magnetic_field, b.magnetic_field, "T"),
        ("temperature", a.temperature, b.temperature, "K"),
    ):
        va, vb = ea.magnitude(unit), eb.magnitude(unit)
        if abs(va - vb) > rtol * max(abs(va), abs(vb), 1e-30):
            raise HybridCompatibilityError(f"subsystems disagree on {label}: {va} vs {vb} {unit}")
