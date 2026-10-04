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

from pydantic import BaseModel, ConfigDict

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


HARTREE_EV = 27.211386245988  # CODATA 2018


class DimerCurve(BaseModel):
    """Interaction energy E(AB, r) - E(A) - E(B) of a diatomic from unrestricted Kohn-Sham DFT."""

    model_config = ConfigDict(frozen=True)
    symbols: tuple[str, str]
    distances_angstrom: list[float]
    interaction_eV: list[float]
    converged: list[bool]
    spin_square: list[float]
    method: str
    pyscf_version: str
    atom_energies_hartree: dict[str, float]


def dimer_curve(
    symbols: tuple[str, str],
    distances_angstrom: list[float],
    *,
    multiplicity: int,
    atom_multiplicities: tuple[int, int],
    basis: str = "def2-TZVP",
    xc: str = "pbe",
    max_cycle: int = 200,
) -> DimerCurve:
    """UKS scan of a diatomic, from the largest to the smallest distance with the previous
    density as guess and second-order (Newton) SCF for robust convergence."""
    try:
        import pyscf
        from pyscf import dft, gto
    except ImportError as exc:
        raise ImportError('PySCF is optional: pip install -e ".[qchem]"') from exc

    def solve(atom: str, spin: int, dm0: Any = None) -> tuple[float, bool, float, Any]:
        mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
        mf = dft.UKS(mol)
        mf.xc, mf.max_cycle = xc, max_cycle
        mf = mf.newton()
        energy = mf.kernel(dm0=dm0) if dm0 is not None else mf.kernel()
        return float(energy), bool(mf.converged), float(mf.spin_square()[0]), mf.make_rdm1()

    atoms = {}
    for sym, mult in zip(symbols, atom_multiplicities, strict=True):
        energy, ok, _, _ = solve(f"{sym} 0 0 0", mult - 1)
        if not ok:
            raise RuntimeError(f"atomic SCF for {sym} did not converge")
        atoms[sym] = energy
    reference = (
        sum(atoms[s] for s in symbols) if symbols[0] != symbols[1] else 2 * atoms[symbols[0]]
    )
    order = sorted(distances_angstrom, reverse=True)
    rows: dict[float, tuple[float, bool, float]] = {}
    dm = None
    for r in order:
        energy, ok, s2, dm = solve(
            f"{symbols[0]} 0 0 0; {symbols[1]} 0 0 {r}", multiplicity - 1, dm
        )
        rows[r] = ((energy - reference) * HARTREE_EV, ok, s2)
    ordered = sorted(rows)
    return DimerCurve(
        symbols=symbols,
        distances_angstrom=ordered,
        interaction_eV=[rows[r][0] for r in ordered],
        converged=[rows[r][1] for r in ordered],
        spin_square=[rows[r][2] for r in ordered],
        method=f"UKS {xc.upper()}/{basis}, Newton SCF (PySCF)",
        pyscf_version=pyscf.__version__,
        atom_energies_hartree=atoms,
    )
