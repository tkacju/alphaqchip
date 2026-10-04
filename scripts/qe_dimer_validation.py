#!/usr/bin/env python
"""Are plane-wave (SSSP) labels valid at short N-C distances? QE vs all-electron PySCF.

The training frames reach down to 0.8 A N-C, where pseudopotential cores
overlap. This check runs the N-C dimer with the labelling settings in Quantum
ESPRESSO (plain PBE, no dispersion) and compares the curve shape
dE(r) = E(r) - E(1.2 A) with the all-electron PySCF curve of
``scripts/short_range_check.py``. Relative energies need no isolated-atom runs.

    python scripts/qe_dimer_validation.py write   --out "$ALPHAQCHIP_DATA/atomistics/nc60/qe_dimers"
    (cluster: experiment=qe_dimer_check runs pw.x on every input)
    python scripts/qe_dimer_validation.py compare \
        --qe "$ALPHAQCHIP_DATA/atomistics/nc60/qe_dimers" \
        --pyscf "$ALPHAQCHIP_RESULTS/short_range_check/short_range_check.json"
"""

from __future__ import annotations

import argparse
import json
from collections.abc import Callable
from pathlib import Path
from typing import Any

DISTANCES = (0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4)
REFERENCE_DISTANCE = 1.2
BOX_ANGSTROM = 15.0


def write_inputs(out: Path, *, ecutwfc: float = 60.0, ecutrho: float = 480.0) -> list[Path]:
    from ase import Atoms

    from alphaqchip.atomistics.dft_labels import SSSP_EFFICIENCY, QESettings, write_qe_inputs

    frames = []
    for r in DISTANCES:
        atoms = Atoms("NC", positions=[[0, 0, 0], [0, 0, r]], cell=[BOX_ANGSTROM] * 3, pbc=True)
        atoms.positions += BOX_ANGSTROM / 2.0
        atoms.info.update({"config_type": "dimer", "r_nc": r})
        frames.append(atoms)
    settings = QESettings(
        pseudopotentials={el: SSSP_EFFICIENCY[el]["filename"] for el in ("C", "N")},
        ecutwfc_ry=ecutwfc, ecutrho_ry=ecutrho, dispersion="none",
    )  # fmt: skip
    return write_qe_inputs(frames, out, settings)


def compare(
    qe_dir: Path,
    pyscf_json: Path,
    *,
    reader: Callable[[Path], tuple[Any | None, str, str | None]] | None = None,
) -> list[dict[str, float]]:
    """Rows of r, dE_QE, dE_all-electron and their difference (eV), relative to 1.2 A."""
    from alphaqchip.atomistics.dft_labels import read_qe_output

    read = reader or read_qe_output
    index = json.loads((qe_dir / "index.json").read_text())
    qe: dict[float, float] = {}
    for entry in index["frames"]:
        atoms, status, _ = read(qe_dir / entry["file"].replace(".pwi", ".pwo"))
        if atoms is None:
            raise RuntimeError(f"{entry['file']}: {status}")
        qe[round(float(entry["info"]["r_nc"]), 3)] = float(atoms.get_potential_energy())
    curve = {
        round(r["r_angstrom"], 3): r["dft_eV"]
        for r in json.loads(pyscf_json.read_text())["N-C"]["rows"]
    }
    ref = REFERENCE_DISTANCE
    rows = []
    for r in sorted(qe):
        if r not in curve:
            continue
        d_qe, d_ae = qe[r] - qe[ref], curve[r] - curve[ref]
        rows.append(
            {"r_angstrom": r, "qe_eV": d_qe, "all_electron_eV": d_ae, "difference_eV": d_qe - d_ae}
        )
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="step", required=True)
    p = sub.add_parser("write")
    p.add_argument("--out", required=True)
    p = sub.add_parser("compare")
    p.add_argument("--qe", required=True)
    p.add_argument("--pyscf", required=True)
    p.add_argument("--tolerance", type=float, default=0.1, help="eV")
    args = parser.parse_args(argv)
    if args.step == "write":
        paths = write_inputs(Path(args.out))
        print(f"{len(paths)} pw.x inputs in {args.out}")
        return 0
    rows = compare(Path(args.qe), Path(args.pyscf))
    print(f"{'r/A':>5} {'QE/eV':>9} {'all-el./eV':>10} {'diff/eV':>8}   (relative to 1.2 A)")
    for row in rows:
        print(
            f"{row['r_angstrom']:5.2f} {row['qe_eV']:9.3f} {row['all_electron_eV']:10.3f} "
            f"{row['difference_eV']:8.3f}"
        )
    valid = [r["r_angstrom"] for r in rows if abs(r["difference_eV"]) <= args.tolerance]
    bad = [r["r_angstrom"] for r in rows if abs(r["difference_eV"]) > args.tolerance]
    print(f"agreement within {args.tolerance} eV at {valid}; outside at {bad}")
    return 1 if any(r >= 0.8 for r in bad) else 0


if __name__ == "__main__":
    raise SystemExit(main())
