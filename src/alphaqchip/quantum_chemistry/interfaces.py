"""Requests and results for spin-Hamiltonian parameter calculations (F3/F4).

Results are TensorSpec objects whose principal values are Estimates, so a DFT
hyperfine tensor plugs directly into the candidate model with fidelity F3 and
its method recorded in provenance. Uncertainty for DFT spin properties must be
stated explicitly (e.g. from functional spread or benchmark error), never
omitted.
"""

from __future__ import annotations

from pathlib import Path
from typing import Literal, Protocol, runtime_checkable

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.core.models import TensorSpec

SpinProperty = Literal["g_tensor", "hyperfine", "zfs", "quadrupole"]


class Geometry(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    symbols: list[str]
    positions_angstrom: list[tuple[float, float, float]]

    def xyz_block(self) -> str:
        return "\n".join(
            f"{s:2s} {x: .8f} {y: .8f} {z: .8f}"
            for s, (x, y, z) in zip(self.symbols, self.positions_angstrom, strict=True)
        )


class SpinParameterRequest(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    name: str
    geometry: Geometry
    charge: int = 0
    multiplicity: int = Field(ge=1, description="2S+1, e.g. 4 for the N@C60 quartet")
    method: str = Field(description="e.g. 'B3LYP', 'TPSSh', 'CASSCF(3,3)/NEVPT2'")
    basis: str = Field(
        description="e.g. 'def2-TZVP' (use EPR-II/EPR-III or core-property bases for hyperfine)"
    )
    properties: tuple[SpinProperty, ...] = ("g_tensor", "hyperfine")
    hyperfine_nuclei: tuple[str, ...] = ()  # element symbols, e.g. ("N",)
    nprocs: int = 1
    memory_mb: int = 4000


class SpinParameterResult(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    request: SpinParameterRequest
    g_tensor: TensorSpec | None = None
    hyperfine: dict[str, TensorSpec] = Field(default_factory=dict)  # atom label -> tensor (Hz)
    zfs: TensorSpec | None = None
    converged: bool
    output_files: list[str] = Field(default_factory=list)


@runtime_checkable
class QuantumChemistryBackend(Protocol):
    name: str
    fidelity: FidelityLevel

    def is_available(self) -> bool: ...

    def prepare(self, request: SpinParameterRequest, workdir: Path) -> list[Path]: ...

    def parse(self, request: SpinParameterRequest, workdir: Path) -> SpinParameterResult: ...
