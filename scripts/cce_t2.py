#!/usr/bin/env python
"""Nuclear-spin-bath-limited electron T2 from a database structure (CCE with PyCCE).

Presets (structures from database records in data/examples/structures/):

* ``nv``    validation: NV- in diamond (COD 9008564), 13C at natural abundance and
            0.35 %; compared with measured Hahn-echo T2 (docs/data_sources.md).
* ``n_c60`` N@C60 in crystalline C60 (Materials Project mp-667273): S = 3/2,
            central transition, 0.35 T; 13C at natural abundance, 0.5 % and 0.1 %.

The computed T2 is an upper bound set by the 13C bath alone. Needs the pinned
PyCCE environment (``make install-cce``). Results are cached by spec hash.

    python scripts/cce_t2.py nv --seeds 10
    python scripts/cce_t2.py n_c60 --seeds 10 --convergence
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.materials.isotopes import isotope, natural_abundances
from alphaqchip.spin.cce import (
    CceSpec,
    CentralSpin,
    Structure,
    bath_t2,
    qubit_states,
    revival_times,
)

ROOT = Path(__file__).resolve().parents[1]
STRUCTURES = ROOT / "data" / "examples" / "structures"
C13_NATURAL = natural_abundances("C")[13]
GAMMA_13C = isotope("C", 13).gamma_hz_per_t  # 13C revivals set the sampling times


def nv_spec(c13: float, seeds: tuple[int, ...], r_bath: float, r_dipole: float) -> CceSpec:
    diamond = Structure.load(STRUCTURES / "diamond_cod-9008564.json")
    alpha, beta = qubit_states(1.0, -1.0, 0.0)
    center = CentralSpin(
        spin=1.0,
        g=2.0030,  # Felton et al., PRB 79, 075203 (2009)
        alpha=alpha,
        beta=beta,
        D_hz=2.872e9,  # Felton 2009
        label="NV- (ms = -1 <-> 0)",
    )
    return CceSpec(
        structure=diamond,
        center=center,
        isotopes={"C": {"13C": c13}},
        field_gauss=(0.0, 0.0, 500.0),
        times_ms=revival_times(2.0, 200, 0.05, GAMMA_13C),
        seeds=seeds,
        r_bath=r_bath,
        r_dipole=r_dipole,
        remove=(("C", (0.0, 0.0, 0.0)),),
        zdir=(1.0, 1.0, 1.0),
    )


def n_c60_spec(c13: float, seeds: tuple[int, ...], r_bath: float, r_dipole: float) -> CceSpec:
    crystal = Structure.load(STRUCTURES / "c60_mp-667273.json")
    crystal = crystal.shifted(crystal.molecule_center())  # nitrogen at the cage centre
    alpha, beta = qubit_states(1.5, 0.5, -0.5)
    center = CentralSpin(
        spin=1.5,
        g=2.00210,  # Stephen et al., arXiv:2601.14321: 2.002 099 09(3) (toluene-d8, 300 K)
        alpha=alpha,
        beta=beta,
        label="N@C60 (S = 3/2, mS = +1/2 <-> -1/2)",
    )
    return CceSpec(
        structure=crystal,
        center=center,
        isotopes={"C": {"13C": c13}},
        field_gauss=(0.0, 0.0, 3500.0),
        times_ms=revival_times(4.0, 200, 0.35, GAMMA_13C),
        seeds=seeds,
        r_bath=r_bath,
        r_dipole=r_dipole,
    )


PRESETS = {
    "nv": (nv_spec, (C13_NATURAL, 0.0035)),
    "n_c60": (n_c60_spec, (C13_NATURAL, 0.005, 0.001)),
}


def run(preset: str, seeds: int, convergence: bool) -> dict[str, Any]:
    make, fractions = PRESETS[preset]
    seed_tuple = tuple(range(1, seeds + 1))
    rows = []
    for c13 in fractions:
        result = bath_t2(make(c13, seed_tuple, 40.0, 8.0))
        rows.append({"c13": c13, **result.summary()})
        print(
            f"{preset:6s} 13C {c13 * 100:6.3f} %: T2 = {rows[-1]['T2_ms']:.3f} ms "
            f"(seeds {rows[-1]['T2_seed_mean_ms']:.3f} +- {rows[-1]['T2_seed_std_ms']:.3f}; "
            f"stretched n = {rows[-1]['stretched_n']:.2f}); bath spins "
            f"{int(np.mean(rows[-1]['bath_sizes']))}",
            flush=True,
        )
    # where the ensemble-averaged curve stays above 1/e (very dilute baths: some
    # configurations hardly decay) use the mean of the per-configuration T2
    t2 = np.array([r["T2_ms"] if np.isfinite(r["T2_ms"]) else r["T2_seed_mean_ms"] for r in rows])
    c = np.array(fractions)
    ok = np.isfinite(t2)
    exponent = (
        float(-np.polyfit(np.log(c[ok]), np.log(t2[ok]), 1)[0]) if ok.sum() > 1 else float("nan")
    )
    print(f"{preset}: T2 ~ c^-{exponent:.2f} over 13C = {c.min() * 100:g}-{c.max() * 100:g} %")
    checks = []
    if convergence:
        for r_bath, r_dipole in ((60.0, 8.0), (40.0, 10.0)):
            result = bath_t2(make(fractions[0], seed_tuple[:3], r_bath, r_dipole))
            checks.append({"r_bath": r_bath, "r_dipole": r_dipole, **result.summary()})
            print(
                f"  convergence r_bath {r_bath} A, r_dipole {r_dipole} A: "
                f"T2 = {checks[-1]['T2_ms']:.3f} ms"
            )
    return {"preset": preset, "rows": rows, "exponent": exponent, "convergence": checks}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("preset", choices=sorted(PRESETS))
    parser.add_argument("--seeds", type=int, default=10, help="bath configurations to average")
    parser.add_argument("--convergence", action="store_true", help="also vary r_bath and r_dipole")
    parser.add_argument(
        "--out", default=None, help="JSON output (default results/cce/<preset>.json)"
    )
    args = parser.parse_args(argv)
    summary = run(args.preset, args.seeds, args.convergence)
    out = Path(args.out) if args.out else ROOT / "results" / "cce" / f"{args.preset}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=2))
    print(f"written: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
