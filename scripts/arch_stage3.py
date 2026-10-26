"""Architecture program, Phase 5: QEC memories with the error channels of the surviving design
point and its variants (alphaqchip.arch.qec_sim; Stim + PyMatching).

**Baseline design point** (the best Stage-1 conditional survivor, with Stage-2 gate numbers):
- deuterated N@C60-C9H8O at 5 K: T2_dd = 2.09 ms (CCE 2H), quasi-static bath 12.6 kHz rms,
  T1e = 0.34 s;
- 4 nm spacing, mixed-isotope classes (14N m_I = 0 + 15N), free-evolution CZ: 626 ns,
  infidelity 2.35e-3 (1.45e-3 coherent, the rest quasi-static);
- single-qubit Gaussian pi at the class-limited Rabi of 1.11 MHz (0.91 us);
- readout of each ancilla through its own shallow NV by resonant readout with a majority of 5
  (NV T2 >= 20 us): 206 us at 0.5 %, initialisation by measurement at 0.5 %;
- data stored in the molecular 14N during readout: swap at B1 = 6 mT and B0 = 0.15 T (1.2e-3
  per swap, dephasing-like). Nitrogen T2n = 100 ms (a what-if; Stage 1 needs >= 17 ms);
  electron flips during storage at t_ro / T1e;
- residual Z Z crosstalk between neighbouring data qubits: 1e-4 per round.

**Variants:** each changes one assumption; the stress cases test the failure map.

Output: docs/arch_program/data/stage3.json and stage3.md.

    PYTHONPATH=src python scripts/arch_stage3.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

from alphaqchip.arch.qec_sim import NoiseParams, memory_point, scan

OUT = Path("docs/arch_program/data")

T2DD, T1E = 2.09e-3, 0.34
T_CZ, T_1Q = 0.626e-6, 0.91e-6
CZ_TOTAL, CZ_COH = 2.35e-3, 1.45e-3
T_GATES = 4 * T_CZ + 4 * T_1Q  # one surface-code round of gates


def island(t2n: float = 0.1, swap: float = 1.2e-3, t_ro: float = 206e-6, p_meas: float = 0.005,
           tracking: float = 1.0, p_zz: float = 1e-4, storage: bool = True,
           t2dd: float = T2DD, t1e: float = T1E, cz_total: float = CZ_TOTAL,
           label: str = "") -> NoiseParams:
    quasi = (cz_total - CZ_COH) / tracking**2  # quasi-static part scales as sigma^2
    p2_dephase = quasi / 0.8 / 2 + T_CZ / t2dd / 2
    p2_depol = CZ_COH / 0.8
    p1 = T_1Q / t2dd / 2 + 1.3e-4 / tracking**2 + 1e-4
    data_z = T_GATES / t2dd / 2
    if storage:
        data_z += t_ro / t2n / 2 + 0.5 * t_ro / t1e + 2 * swap
        data_x = 0.5 * t_ro / t1e
    else:
        data_z += t_ro / t2dd / 2
        data_x = t_ro / t1e / 2
    return NoiseParams(p2_depol=p2_depol, p2_dephase=p2_dephase, p1=p1, data_z=min(data_z, 0.5),
                       data_x=data_x, data_depol=2e-4, p_meas=p_meas, p_init=p_meas, p_zz=p_zz,
                       label=label)


def scenarios() -> dict[str, NoiseParams]:
    base = island(label="5 K island baseline")
    best = island(t2n=1.0, swap=4.7e-4, tracking=3.0, label="5 K island, plausible best")
    return {
        "baseline": base,
        "T2n = 1 s": island(t2n=1.0, label="nitrogen T2 1 s"),
        "3x frequency tracking": island(tracking=3.0, label="3x tracking"),
        "swap at 17 mT": island(swap=4.7e-4, label="B1 17 mT"),
        "plausible best": best,
        "crosstalk ZZ 1e-3": island(p_zz=1e-3, label="ZZ 1e-3"),
        "single-shot readout (6.8 %, 41 us)": island(t_ro=41e-6, p_meas=0.068,
                                                     label="single shot"),
        "no nuclear storage": island(storage=False, label="no storage"),
        "T2n = 17 ms (Stage-1 minimum)": island(t2n=0.017, label="T2n 17 ms"),
        "250 K purified what-if, ideal 1 us readout": island(
            t2dd=0.501e-3, t1e=0.25e-3, storage=False, t_ro=1e-6, p_meas=0.0, cz_total=2.25e-3,
            label="250 K what-if"),
        "300 K purified what-if, ideal 1 us readout": island(
            t2dd=0.335e-3, t1e=0.168e-3, storage=False, t_ro=1e-6, p_meas=0.0,
            cz_total=2.25e-3, label="300 K what-if"),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    out: dict[str, Any] = {"scenarios": {}}
    t0 = time.time()
    for name, n in scenarios().items():
        res = {"surface": scan("surface", (3, 5, 7), n, max_shots=600_000, target_errors=400),
               "repetition": scan("repetition", (3, 5, 7, 9), n, max_shots=600_000,
                                  target_errors=400)}
        out["scenarios"][name] = res
        s, r = res["surface"], res["repetition"]
        print(f"{name}: surface " + ", ".join(f"d{p['d']} {p['per_round']:.2e}"
                                             for p in s["points"])
              + f" Lambda {[round(x, 2) for x in s['Lambda']]}; repetition "
              + ", ".join(f"d{p['d']} {p['per_round']:.2e}" for p in r["points"])
              + f" Lambda {[round(x, 2) for x in r['Lambda']]}", flush=True)
    # boundary check: three times as many rounds (the per-round rate should not move much)
    base = scenarios()["baseline"]
    out["baseline_rounds_3d"] = {
        "surface": [memory_point("surface", d, base, rounds=3 * d, max_shots=600_000,
                                 target_errors=400) for d in (3, 5, 7)]}
    print("baseline, rounds = 3d: " + ", ".join(
        f"d{p['d']} {p['per_round']:.2e}" for p in out["baseline_rounds_3d"]["surface"]))
    out["walltime_s"] = time.time() - t0
    (OUT / "stage3.json").write_text(json.dumps(out, indent=1, default=float))
    lines = ["# Stage-3 QEC memories (Stim + PyMatching)", "",
             "Generated by `scripts/arch_stage3.py`; channels in `stage3.json` (per scenario). "
             "Logical error per round with 95 % intervals in the JSON; Lambda = eps(d) / "
             "eps(d + 2).", "",
             "| scenario | surface d=3 | d=5 | d=7 | Lambda (3->5, 5->7) | repetition d=3 | "
             "d=5 | d=7 | d=9 | Lambda |", "|---|---|---|---|---|---|---|---|---|---|"]
    for name, res in out["scenarios"].items():
        s, r = res["surface"], res["repetition"]
        lines.append(f"| {name} | " + " | ".join(f"{p['per_round']:.2e}" for p in s["points"])
                     + f" | {', '.join(f'{x:.2f}' for x in s['Lambda'])} | "
                     + " | ".join(f"{p['per_round']:.2e}" for p in r["points"])
                     + f" | {', '.join(f'{x:.2f}' for x in r['Lambda'])} |")
    lines += ["", "Noise channels per scenario:", ""]
    for name, res in out["scenarios"].items():
        nz = res["surface"]["noise"]
        lines.append(f"- {name}: CZ depol {nz['p2_depol']:.1e} + dephasing {nz['p2_dephase']:.1e}"
                     f"/qubit; 1q {nz['p1']:.1e}; data Z {nz['data_z']:.1e}, X {nz['data_x']:.1e}"
                     f" per round; meas/init {nz['p_meas']:.1e}; ZZ {nz['p_zz']:.0e}")
    b3 = out["baseline_rounds_3d"]["surface"]
    lines += ["", "Boundary check (baseline, rounds = 3d): " + ", ".join(
        f"d = {p['d']}: {p['per_round']:.2e}" for p in b3)]
    (OUT / "stage3.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
