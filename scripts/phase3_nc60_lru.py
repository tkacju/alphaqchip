"""Phase III B2: characterise the dipolar-flag conditional satellite repair (alphaqchip.phase3.
nc60_lru) and find its operating point.

**Scans** (exact time-stepped dynamics of target x flag x one same-class spectator, averaged
over quasi-static detunings with 3-point Gauss-Hermite per noise source):
- **flag** = NV (for ancilla molecules) or the neighbouring ancilla molecule (for data
  molecules). The NV flag is run with its reference state in mS = 0 (the naive design) and in
  mS = -1. In -1 the flag's dipolar shift detunes the target from same-class neighbours,
  which suppresses the resonant flip-flop during the repair window;
- **pulse length** in units of 1/J (flag and repair): 1.5 / 2 / 3;
- **flag quasi-static noise:** NV 20 / 50 / 80 kHz (shallow-NV T2* ~ 3-10 us), molecule
  12.6 kHz;
- **spectator:** none / parked (|+3/2>) at 25 / 35 / 50 nm / active at 25 nm.

**Reported per case:**
- detection probability, false positive / negative (including the flag readout error);
- repair success;
- the error induced on a non-leaked qubit (induced leakage + qubit process infidelity, with the
  deterministic phases calibrated out);
- spectator disturbance;
- added time (coherent part and with the flag readout).

Output: docs/phase3/data/nc60_lru.json.
"""

from __future__ import annotations

import json
import time
from dataclasses import replace
from pathlib import Path
from typing import Any

from alphaqchip.phase3 import nc60_lru as lru

OUT = Path("docs/phase3/data")
KEYS = ("detection_probability", "false_positive", "false_negative", "repair_success",
        "p_leak_induced", "qubit_fidelity", "repair_induced_error", "spectator_disturbance",
        "added_time_coherent_s", "added_time_s", "j_tf_hz")


def run(cfg: lru.LRUConfig) -> dict[str, Any]:
    r = lru.characterise(cfg, gh=3, steps=160)
    return {k: r[k] for k in KEYS} | {"config": r["config"]}


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    nv = lru.LRUConfig(flag="nv", spectator="none")
    for w in (1.5, 2.0, 3.0):
        for sig in (20e3, 50e3, 80e3):
            cfg = replace(nv, flag_widths=w, repair_widths=w, sigma_flag_hz=sig)
            rows.append({"group": "nv_width_noise", **run(cfg)})
            print("nv", w, sig, {k: round(rows[-1][k], 6) for k in KEYS[:8]}, flush=True)
    mol = lru.LRUConfig(flag="molecule", spectator="none", sigma_flag_hz=12.6e3)
    for w in (1.5, 2.0, 3.0):
        cfg = replace(mol, flag_widths=w, repair_widths=w)
        rows.append({"group": "molecule_width", **run(cfg)})
        print("mol", w, {k: round(rows[-1][k], 6) for k in KEYS[:8]}, flush=True)
    for flag, base in (("nv", replace(nv, sigma_flag_hz=50e3, flag_widths=2.0,
                                      repair_widths=2.0)),
                       ("nv_ref-1", replace(nv, sigma_flag_hz=50e3, flag_widths=2.0,
                                            repair_widths=2.0, nv_reference=-1.0)),
                       ("molecule", replace(mol, flag_widths=2.0, repair_widths=2.0))):
        for spec, r_ts in (("parked", 25.0), ("parked", 35.0), ("parked", 50.0),
                           ("active", 25.0)):
            cfg = replace(base, spectator=spec, r_ts_nm=r_ts, r_sf_nm=r_ts)
            rows.append({"group": f"{flag}_spectator", **run(cfg)})
            print(flag, spec, r_ts, {k: round(rows[-1][k], 6) for k in KEYS[:8]},
                  f"({time.time() - t0:.0f} s)", flush=True)
    (OUT / "nc60_lru.json").write_text(json.dumps({"rows": rows, "runtime_s": time.time() - t0},
                                                  indent=1, default=float))


if __name__ == "__main__":
    main()
