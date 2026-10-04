"""ORCA adapter: input generation for EPR property calculations.

ORCA is licensed separately and is not installed by this package; the
executable is taken from ``$ORCA_EXE``. Input syntax follows the ``%eprnmr``
block convention; verify keywords against the manual of the ORCA version on
the cluster before production use. Output parsing is not implemented yet.
"""

from __future__ import annotations

import os
import shutil
from pathlib import Path

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.quantum_chemistry.interfaces import SpinParameterRequest, SpinParameterResult


class OrcaBackend:
    name = "orca"

    def __init__(self, fidelity: FidelityLevel = FidelityLevel.F3_DFT) -> None:
        self.fidelity = fidelity

    def executable(self) -> str | None:
        exe = os.environ.get("ORCA_EXE")
        return exe if exe and Path(exe).exists() else shutil.which("orca")

    def is_available(self) -> bool:
        return self.executable() is not None

    def render_input(self, request: SpinParameterRequest) -> str:
        lines = [
            f"# AlphaQChip generated input: {request.name}",
            "# TEMPLATE - verify keywords against your ORCA version before production use.",
            f"! UKS {request.method} {request.basis} TightSCF",
            f"%pal nprocs {request.nprocs} end",
            f"%maxcore {request.memory_mb}",
            "%eprnmr",
        ]
        if "g_tensor" in request.properties:
            lines.append("  gtensor true")
        if "zfs" in request.properties:
            lines.append("  dtensor ssandso")
        if "hyperfine" in request.properties:
            for element in request.hyperfine_nuclei or ("N",):
                lines.append(f"  Nuclei = all {element} {{ aiso, adip, aorb, fgrad }}")
        lines += [
            "end",
            f"* xyz {request.charge} {request.multiplicity}",
            request.geometry.xyz_block(),
            "*",
            "",
        ]
        return "\n".join(lines)

    def prepare(self, request: SpinParameterRequest, workdir: Path) -> list[Path]:
        workdir.mkdir(parents=True, exist_ok=True)
        path = workdir / f"{request.name}.inp"
        path.write_text(self.render_input(request))
        return [path]

    def parse(self, request: SpinParameterRequest, workdir: Path) -> SpinParameterResult:
        raise NotImplementedError(
            "ORCA output parsing is not implemented yet (planned: parse the EPR property block "
            "into TensorSpec with F3 provenance and an explicit method-uncertainty estimate)."
        )
