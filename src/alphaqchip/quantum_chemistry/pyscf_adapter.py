"""PySCF adapter (optional: ``pip install -e ".[qchem]"``).

PySCF builds molecules and runs SCF here; EPR properties need the separate
``pyscf-properties`` extension. The parent project's earlier attempt at an
open-shell N@C60 UKS calculation did not converge (learning 2026-09-13
"local EXYZ procedure"); expect to need careful initial guesses (e.g. from
the fragment N atom quartet) and level shifting.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.quantum_chemistry.interfaces import SpinParameterRequest, SpinParameterResult


class PySCFBackend:
    name = "pyscf"

    def __init__(self, fidelity: FidelityLevel = FidelityLevel.F3_DFT) -> None:
        self.fidelity = fidelity

    def is_available(self) -> bool:
        try:
            import pyscf  # noqa: F401
        except ImportError:
            return False
        return True

    def build_molecule(self, request: SpinParameterRequest) -> Any:
        if not self.is_available():
            raise ImportError('PySCF is optional: pip install -e ".[qchem]"')
        from pyscf import gto

        atoms = [
            (s, p)
            for s, p in zip(
                request.geometry.symbols, request.geometry.positions_angstrom, strict=True
            )
        ]
        return gto.M(
            atom=atoms, basis=request.basis, charge=request.charge, spin=request.multiplicity - 1
        )

    def prepare(self, request: SpinParameterRequest, workdir: Path) -> list[Path]:
        workdir.mkdir(parents=True, exist_ok=True)
        path = workdir / f"{request.name}.json"
        path.write_text(request.model_dump_json(indent=2))
        return [path]

    def parse(self, request: SpinParameterRequest, workdir: Path) -> SpinParameterResult:
        raise NotImplementedError(
            "PySCF spin-property workflow not implemented yet (see docs/roadmap.md)"
        )
