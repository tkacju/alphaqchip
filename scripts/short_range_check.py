#!/usr/bin/env python
"""Where is the ZBL universal potential valid? DFT dimer curves of N-C and C-C versus ZBL.

UKS PBE/def2-TZVP (all-electron, PySCF) interaction energies E(AB, r) - E(A) - E(B)
are compared with the ZBL pair energy. The result sets the switching radii of the
short-range correction used with the ML potential (roadmap: NequIP step 7):
ZBL alone below ``r_inner`` (agreement within 5 %), blended up to ``r_outer``
(the smallest separation present in the DFT training set).

    python scripts/short_range_check.py --out "$ALPHAQCHIP_RESULTS/short_range_check"

Needs ``pip install -e ".[qchem]"``; about a minute on a laptop.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

from alphaqchip.atomistics.short_range import zbl_comparison, zbl_valid_radius
from alphaqchip.quantum_chemistry.pyscf_adapter import dimer_curve

DISTANCES = [0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.9, 1.0, 1.1,
             1.2, 1.3, 1.4, 1.6, 2.0, 2.5, 3.0]  # fmt: skip
#: (pair, molecule multiplicity, atom multiplicities, nuclear charges)
PAIRS = {
    "N-C": (("N", "C"), 2, (4, 3), (7, 6)),  # CN radical X2Sigma+; N 4S, C 3P
    "C-C": (("C", "C"), 1, (3, 3), (6, 6)),  # C2 X1Sigma_g+; C 3P
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    results = os.environ.get("ALPHAQCHIP_RESULTS", "results")
    parser.add_argument("--out", default=str(Path(results) / "short_range_check"))
    parser.add_argument("--basis", default="def2-TZVP")
    parser.add_argument("--xc", default="pbe")
    args = parser.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    report = {}
    for name, (symbols, mult, atom_mult, (z1, z2)) in PAIRS.items():
        curve = dimer_curve(
            symbols, DISTANCES, multiplicity=mult, atom_multiplicities=atom_mult,
            basis=args.basis, xc=args.xc,
        )  # fmt: skip
        rows = zbl_comparison(curve.distances_angstrom, curve.interaction_eV, z1, z2)
        for row, ok, s2 in zip(rows, curve.converged, curve.spin_square, strict=True):
            row["scf_converged"], row["spin_square"] = ok, s2
        report[name] = {
            "method": curve.method,
            "pyscf": curve.pyscf_version,
            "zbl_within_5pct_below_angstrom": zbl_valid_radius(rows, 0.05),
            "zbl_within_20pct_below_angstrom": zbl_valid_radius(rows, 0.20),
            "minimum": min(rows, key=lambda r: r["dft_eV"]),
            "rows": rows,
        }
        print(f"\n{name}: {curve.method}")
        print(f"{'r/A':>5} {'DFT/eV':>10} {'ZBL/eV':>10} {'DFT/ZBL':>8}  SCF  <S^2>")
        for row in rows:
            print(
                f"{row['r_angstrom']:5.2f} {row['dft_eV']:10.3f} {row['zbl_eV']:10.3f} "
                f"{row['ratio']:8.3f}  {'ok ' if row['scf_converged'] else 'NO '} "
                f"{row['spin_square']:.3f}"
            )
        print(
            f"ZBL within 5 % below {report[name]['zbl_within_5pct_below_angstrom']} A, "
            f"within 20 % below {report[name]['zbl_within_20pct_below_angstrom']} A"
        )
    (out / "short_range_check.json").write_text(json.dumps(report, indent=2))
    unconverged = [n for n, r in report.items() for row in r["rows"] if not row["scf_converged"]]
    return 1 if unconverged else 0


if __name__ == "__main__":
    raise SystemExit(main())
