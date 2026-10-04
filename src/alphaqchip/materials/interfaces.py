"""Materials-simulation interfaces (DFT / MLIP-level properties of hosts and defects).

Planned backends: Quantum ESPRESSO, CP2K, VASP (licence permitting) for defect
formation energies, charge-transition levels, strain response and
(with ORCA/PySCF) spin-Hamiltonian parameters. None is wired in yet; requests
are typed so that backends and job generators can be added without touching
the candidate model.
"""

from __future__ import annotations

from typing import Literal, Protocol, runtime_checkable

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.core.estimate import Estimate

MaterialProperty = Literal[
    "relaxed_structure",
    "band_gap",
    "defect_formation_energy",
    "charge_transition_levels",
    "zero_phonon_line",
    "strain_coupling",
    "phonon_spectrum",
]


class MaterialsRequest(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    material_key: str
    structure_file: str | None = Field(default=None, description="Relative to $ALPHAQCHIP_DATA.")
    properties: tuple[MaterialProperty, ...]
    method: str = Field(description="e.g. 'PBE-D3/PAW', 'HSE06', 'MACE-MP-0'")
    charge: int = 0
    spin_multiplicity: int = 1


class MaterialsResult(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    request: MaterialsRequest
    values: dict[str, Estimate]
    artifacts: dict[str, str] = Field(default_factory=dict)


@runtime_checkable
class MaterialsSimulator(Protocol):
    name: str
    fidelity_level: FidelityLevel

    def is_available(self) -> bool: ...

    def run(self, request: MaterialsRequest, workdir: str) -> MaterialsResult: ...


class UnavailableMaterialsSimulator:
    """Explicit placeholder that fails loudly instead of returning fabricated numbers."""

    def __init__(self, name: str, fidelity_level: FidelityLevel = FidelityLevel.F3_DFT) -> None:
        self.name = name
        self.fidelity_level = fidelity_level

    def is_available(self) -> bool:
        return False

    def run(self, request: MaterialsRequest, workdir: str) -> MaterialsResult:
        raise NotImplementedError(
            f"materials backend {self.name!r} is not integrated yet (see docs/roadmap.md)"
        )
