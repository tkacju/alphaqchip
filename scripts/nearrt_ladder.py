#!/usr/bin/env python
"""Near-room-temperature design study (2026-10-19), step 1: the temperature ladder.

For each architecture class, the error of its binding operation per QEC round, from 4 K to 300 K,
from measured temperature laws only. The highest temperature at which an architecture class
closes a round is where its curve crosses its threshold.

Measured laws (references in the evidence base):
- N@C60-C9H8O electron T1: 174 us at 295 K, 1/T1 ~ T^2.2 above 20 K (Chen et al. 2026,
  preprint); `alphaqchip.arch.hybrid.molecule_t1`.
- NV electron T1: the Cambria et al. 2023 fit (`alphaqchip.spin.nv_relaxation.t1`).
- NV readout:
  - resonant single-shot, majority of five, 0.2-0.3 ms at 0.5 % error, only at <= ~10 K
    (Robledo et al. 2011);
  - non-resonant repetitive (any temperature): contrast 0.3, 0.05 (confocal) to 0.3 (solid
    immersion lens or nanophotonics) photons per shot, 3 us per repetition (photon-budget model
    of `alphaqchip.arch.hybrid`).
- Pentacene triplet at room temperature (Mena et al., PRL 133, 120801 (2024)): Hahn T2 1.17 us,
  sublevel populations 0.76 / 0.16 / 0.08.
- Triplet-mediated nuclear CPHASE in 220 ns (Filidou et al., Nat. Phys. 8, 596 (2012)).

Architecture classes:
- **A, molecular electron qubits read through an NV:** the N@C60 electron must survive its own
  readout (failure mode F1).
- **B, the island:** data stored in the molecule's nitrogen during resonant NV readout. Above
  ~10 K, resonant readout is unavailable and the storage must survive a non-resonant readout;
  T2n <= T1e.
- **C, NV cells with nuclear memories, linked by molecular chains (network surface code):** the
  cell's binding errors are the NV T1 during electron-mediated gates (~1 ms DD gates to 13C
  pairs) and the memory leakage during the cell's own readout. Threshold 0.82 % per cell
  operation (Nickerson, Li and Benjamin, Nat. Commun. 4, 1756 (2013)).
- **D, transient-electron registers:** nuclear-spin data, photo-excited triplet for gates. The
  gate error is the triplet decoherence during the gate. Only the room-temperature point is
  measured.

Output: results/near_rt/ladder.json and the figure in docs/near_rt/figures/.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.special import erfcinv

from alphaqchip.arch.hybrid import molecule_t1
from alphaqchip.spin import nv_relaxation

OUT = Path("results/near_rt")
TEMPS = np.array([4, 5, 7, 10, 15, 20, 30, 40, 50, 60, 77, 90, 100, 120, 150, 180, 200, 230,
                  250, 273, 295], dtype=float)
THRESH_MONO = 0.01  # circuit-level surface code, order of magnitude
THRESH_CELL = 0.0082  # network of cells with >= 10 % link errors (Nickerson 2013)


def nonresonant_readout_time(eps: float, photons: float, contrast: float = 0.3,
                             t_rep: float = 3e-6) -> float:
    snr1 = contrast * math.sqrt(photons) / math.sqrt(2.0)
    need = math.sqrt(2.0) * float(erfcinv(2.0 * eps))
    return (need / snr1) ** 2 * t_rep


def nv_rate(t_k: float) -> float:
    """Probability rate of an electron T1 event during a gate, electron in superposition
    (Phase III event model): 2.5 / (3 T1)."""
    return 2.5 / (3.0 * nv_relaxation.t1(t_k))


def class_a(t_k: float, photons: float) -> float:
    """N@C60 electron read through an NV, non-resonant above 10 K, resonant below."""
    t_read = 0.25e-3 if t_k <= 10 else nonresonant_readout_time(0.005, photons)
    return 1.0 - math.exp(-t_read / molecule_t1(t_k))


def class_b(t_k: float, photons: float, swap: float = 7.6e-4) -> float:
    """Island: nitrogen storage during readout (T2n <= T1e, capped at the measured 135 ms of
    pristine 15N@C60) plus two swaps per round."""
    t_read = 0.25e-3 if t_k <= 10 else nonresonant_readout_time(0.005, photons)
    t2n = min(molecule_t1(t_k), 0.135)
    return 1.0 - math.exp(-t_read / t2n) + 2 * swap


def class_c(t_k: float, photons: float, t_gate: float = 1e-3, field_t: float = 1.0) -> float:
    """NV cell: four electron-mediated gates per round (T1 floor) plus the memory leakage of a
    protected 13C pair during the cell's own readout (Phase IV best site, 2.75e-4 per 200
    repetitions at 0.5 T, scaling as 1/B^2 and with the number of repetitions)."""
    t_read = nonresonant_readout_time(0.005, photons)
    reps = t_read / 3e-6
    leak = 2.75e-4 * (reps / 200.0) * (0.5 / field_t) ** 2
    gates = 1.0 - math.exp(-4 * t_gate * nv_rate(t_k))
    return gates + leak


GAMMA_13C = 10.7084e6


def class_c_opt(t_k: float, photons: float, field_t: float, k_gate: float,
                c_leak: float = 2.6, gates: int = 4) -> dict[str, float]:
    """NV cell with the transverse coupling A_perp of its memory pair optimised: four gates of
    duration k_gate / A_perp (k = 12: the Phase IV DD-only CNOT, 1133 us at 10.9 kHz; k = 2:
    optimal control near the interaction bound) against the readout leakage
    c N (A_perp / gamma B)^2 (c fitted on 257 computed pairs, P10 2.6; real_physics/README §5)."""
    t_read = nonresonant_readout_time(0.005, photons)
    reps = t_read / 3e-6
    rate = nv_rate(t_k)
    a = np.logspace(2.5, 6.5, 4001)
    gate = 1.0 - np.exp(-gates * k_gate / a * rate)
    leak = c_leak * reps * (a / (GAMMA_13C * field_t)) ** 2
    tot = gate + leak
    i = int(np.argmin(tot))
    return {"error": float(tot[i]), "a_perp_hz": float(a[i]), "gate_part": float(gate[i]),
            "leak_part": float(leak[i]), "t_gate_s": float(k_gate / a[i]), "reps": reps}


def link_error(t_k: float, length_nm: float, spacing_nm: float, t2_bath: float) -> float:
    """A molecular chain link (global ABAB control): one hop = three controlled operations of
    ~1/J each (J = 52 MHz nm^3 / a^3, in-plane); decoherence T2e = min(T2_bath, 2/3 T1e(T))."""
    j = 52.04e6 / spacing_nm**3
    hops = length_nm / spacing_nm
    t = hops * 3.0 / j
    t2e = min(t2_bath, (2.0 / 3.0) * molecule_t1(t_k))
    return float(1.0 - math.exp(-t / t2e))


def class_d_room() -> dict[str, float]:
    """Transient triplet at 295 K: a 220 ns CPHASE against the measured 1.17 us Hahn T2."""
    t2 = 1.17e-6
    gate = 220e-9
    return {"gate_error": 1 - math.exp(-gate / t2), "init_error": 1 - 0.76, "T2_us": 1.17,
            "gate_ns": 220.0}


def crossing(temps: np.ndarray, errs: np.ndarray, thresh: float) -> float | None:
    ok = errs <= thresh
    if not ok.any():
        return None
    return float(temps[ok].max())


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for t in TEMPS:
        row = {"T_K": float(t), "nv_T1_s": nv_relaxation.t1(float(t)),
               "molecule_T1_s": molecule_t1(float(t))}
        for ph, tag in ((0.05, "confocal"), (0.3, "sil")):
            row[f"A_{tag}"] = class_a(float(t), ph)
            row[f"B_{tag}"] = class_b(float(t), ph)
            row[f"C_{tag}"] = class_c(float(t), ph)
        rows.append(row)
    out: dict[str, object] = {"rows": rows, "class_D_room_temperature": class_d_room(),
                              "thresholds": {"monolithic": THRESH_MONO, "cell": THRESH_CELL},
                              "readout_times_s": {
                                  "confocal_0.5pct": nonresonant_readout_time(0.005, 0.05),
                                  "sil_0.5pct": nonresonant_readout_time(0.005, 0.3)}}
    temps = np.array([r["T_K"] for r in rows])
    maxima = {}
    for key, thr in (("A", THRESH_MONO), ("B", THRESH_MONO), ("C", THRESH_CELL)):
        for tag in ("confocal", "sil"):
            maxima[f"{key}_{tag}"] = crossing(temps, np.array([r[f"{key}_{tag}"] for r in rows]),
                                              thr)
    out["max_temperature_K"] = maxima
    # optimised NV cells and molecular links
    scen = {"DD gates (k=12), 1 T, SIL": (0.3, 1.0, 12.0),
            "DD gates (k=12), 3 T, SIL": (0.3, 3.0, 12.0),
            "optimal control (k=2), 3 T, SIL": (0.3, 3.0, 2.0),
            "optimal control (k=2), 3 T, 3 photons/shot": (3.0, 3.0, 2.0)}
    cells = {}
    for name, (ph, b, k) in scen.items():
        curve = [{"T_K": float(t), **class_c_opt(float(t), ph, b, k)} for t in TEMPS]
        cells[name] = {"curve": curve,
                       "max_T_K": crossing(temps, np.array([c["error"] for c in curve]),
                                           THRESH_CELL)}
    out["nv_cells_optimised"] = cells
    links = {}
    for name, (length, a, t2b) in {"100 nm, 3 nm spacing, deuterated (T2 bath 2 ms)":
                                   (100.0, 3.0, 2e-3),
                                   "50 nm, 3 nm spacing, deuterated": (50.0, 3.0, 2e-3),
                                   "100 nm, 2 nm spacing, deuterated": (100.0, 2.0, 2e-3),
                                   "100 nm, 3 nm spacing, protonated (16.7 us)":
                                   (100.0, 3.0, 16.7e-6)}.items():
        curve = [{"T_K": float(t), "error": link_error(float(t), length, a, t2b)} for t in TEMPS]
        links[name] = {"curve": curve,
                       "max_T_K_at_10pct": crossing(temps, np.array([c["error"] for c in curve]),
                                                    0.10)}
    out["molecular_links"] = links
    print("optimised NV cells, max T (K):", {k: v["max_T_K"] for k, v in cells.items()})
    print("molecular links, max T at 10 % (K):",
          {k: v["max_T_K_at_10pct"] for k, v in links.items()})
    (OUT / "ladder.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({"max_temperature_K": maxima, "readout_times_s": out["readout_times_s"],
                      "class_D_room_temperature": out["class_D_room_temperature"]}, indent=1))
    for r in rows:
        if r["T_K"] in (4, 10, 20, 77, 100, 120, 150, 200, 295):
            print(f"{r['T_K']:5.0f} K  NV T1 {r['nv_T1_s']:.3g} s  "
                  f"mol T1 {r['molecule_T1_s']:.3g} s  A {r['A_sil']:.2e}  "
                  f"B {r['B_sil']:.2e}  C {r['C_sil']:.2e} (SIL)  "
                  f"C {r['C_confocal']:.2e} (confocal)")


if __name__ == "__main__":
    main()
