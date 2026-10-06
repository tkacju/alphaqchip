"""PyCCE worker: runs in the pinned PyCCE environment (``make install-cce``), not here.

It imports nothing from alphaqchip, so it runs under any interpreter that has PyCCE
1.1.1 and ASE. ``alphaqchip.spin.cce`` writes the spec and reads the result.

Usage: python _cce_worker.py spec.json result.json

Units follow PyCCE: lengths in angstrom, times in ms, fields in gauss, zero-field
splitting in kHz, gyromagnetic ratios in rad/(ms G).
"""

from __future__ import annotations

import json
import sys
import warnings
from importlib import metadata

PYCCE_FREE_ELECTRON_G = 2.00231930436  # PyCCE's ELECTRON_GYRO corresponds to the free electron


def main(spec_path: str, out_path: str) -> int:
    warnings.filterwarnings("ignore")
    import numpy as np
    import pycce
    from ase import Atoms
    from pycce.constants import ELECTRON_GYRO

    with open(spec_path) as fh:
        spec = json.load(fh)
    st = spec["structure"]
    atoms = Atoms(symbols=st["symbols"], positions=st["positions"], cell=st["cell"], pbc=True)
    cell = pycce.BathCell.from_ase(atoms)
    if spec.get("zdir"):
        cell.zdir = spec["zdir"]
    isotopes = [
        (isotope, fraction)
        for element in spec["isotopes"].values()
        for isotope, fraction in element.items()
    ]
    cell.add_isotopes(*isotopes)
    center = spec["center"]
    gyro = ELECTRON_GYRO * center["g"] / PYCCE_FREE_ELECTRON_G
    times = np.asarray(spec["times_ms"], dtype=float)
    remove = [(symbol, list(position)) for symbol, position in spec.get("remove", [])] or None
    curves, sizes = [], []
    for seed in spec["seeds"]:
        np.random.seed(seed)  # noqa: NPY002 - PyCCE draws from the legacy global RNG
        bath = cell.gen_supercell(spec["supercell"], remove=remove, seed=seed)
        central = pycce.CenterArray(
            spin=center["spin"],
            position=center["position"],
            D=center["D_khz"],
            gyro=gyro,
            alpha=center["alpha"],
            beta=center["beta"],
        )
        calc = pycce.Simulator(
            spin=central,
            bath=bath,
            r_bath=spec["r_bath"],
            r_dipole=spec["r_dipole"],
            order=spec["order"],
            magnetic_field=spec["field_gauss"],
            pulses=spec["pulses"],
        )
        coherence = calc.compute(times, method="cce", quantity="coherence")
        curves.append([float(x) for x in np.abs(coherence)])
        sizes.append(int(calc.bath.size))
    result = {
        "coherence": curves,
        "bath_sizes": sizes,
        "versions": {
            "pycce": metadata.version("pycce"),
            "numpy": np.__version__,
            "python": sys.version.split()[0],
        },
    }
    with open(out_path, "w") as fh:
        json.dump(result, fh)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], sys.argv[2]))
