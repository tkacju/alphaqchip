"""Typed material / component specifications for candidate architectures.

``MaterialSpec`` is a discriminated union over ``kind``. Hybrid composition
helpers live in :mod:`alphaqchip.candidates.hybrid` (imported explicitly to keep
this package free of import cycles with :mod:`alphaqchip.core.models`).
"""

from typing import Annotated

from pydantic import Field

from alphaqchip.candidates.base import MaterialBase
from alphaqchip.candidates.crystal import CrystalHostSpec
from alphaqchip.candidates.defect import PointDefectSpec
from alphaqchip.candidates.electronic import (
    ElectronicElementSpec,
    SemiconductorDeviceSpec,
    SuperconductingCircuitSpec,
)
from alphaqchip.candidates.molecule import EndohedralFullereneSpec, MoleculeSpec
from alphaqchip.candidates.photonic import PhotonicElementSpec

MaterialSpec = Annotated[
    MoleculeSpec
    | EndohedralFullereneSpec
    | CrystalHostSpec
    | PointDefectSpec
    | PhotonicElementSpec
    | ElectronicElementSpec
    | SuperconductingCircuitSpec
    | SemiconductorDeviceSpec,
    Field(discriminator="kind"),
]

__all__ = [
    "CrystalHostSpec",
    "ElectronicElementSpec",
    "EndohedralFullereneSpec",
    "MaterialBase",
    "MaterialSpec",
    "MoleculeSpec",
    "PhotonicElementSpec",
    "PointDefectSpec",
    "SemiconductorDeviceSpec",
    "SuperconductingCircuitSpec",
]
