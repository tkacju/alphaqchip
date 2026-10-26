#!/usr/bin/env python
"""Island v2: the echo-protected electron-nitrogen swap (15N and 14N, linear and circular rf,
2-10 mT, 0.15 T, the island's noise: 12.6 kHz quasi-static, T2 2.09 ms).

    PYTHONPATH=src python scripts/nearrt_echo_swap.py
"""

from __future__ import annotations

import json
from pathlib import Path

from alphaqchip.realphys import island_swap as isw

OUT = Path("results/real_physics/island_swap")


def main() -> None:
    rows = []
    for iso in ("15N", "14N"):
        mol = isw.Molecule(iso, 0.15)
        for pol in ("circular", "linear"):
            for b1 in (2e-3, 6e-3, 10e-3):
                spec = isw.SwapSpec(b1_t=b1, rf_mode="rwa", polarization=pol, t2=2.09e-3,
                                    sigma_qs_hz=12.6e3)
                r = isw.one_way_echo(mol, spec, nodes=9)
                rows.append(r)
                print(f"echo {iso} {pol:8s} B1={b1 * 1e3:4.0f} mT: error {r['error']:.2e}",
                      flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "echo_swap.json").write_text(json.dumps(rows, indent=1, default=float))


if __name__ == "__main__":
    main()
