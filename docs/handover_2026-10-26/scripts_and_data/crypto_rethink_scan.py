"""Crypto-scale rethink (2026-10-25): numbers behind outputs/2026-10-25_crypto-scale-rethink.md.

Question: assuming the planned experiments hold, what is the cheapest NV-chip machine that is
cryptographically relevant (RSA-2048, ECC-256), and what limits it?

Model (all [N] = computed here from stated assumptions; [M] = measured, with reference;
[A] = assumption):
- QEC round time t_r: scenarios 60 us, 300 us, 1 ms (go-plan section 11 range).
- One logical layer (lattice-surgery CNOT or Toffoli teleport) = 2 d rounds [A].
- Code distance d from the per-cell error p and threshold p_th = 1 % (circuit-level surface code
  [A]) for a target logical error 1e-12 per layer: p_L = 0.1 (p/p_th)^((d+1)/2).
- Cells per logical qubit = 2 d^2 (data + ancilla) [A].
- Depth-optimised arithmetic [A]: windowed multiply (window w = 5, lookup depth 2^w) with
  carry-lookahead adders (depth ~4 log2 n, Draper et al. 2004); modular overhead x1.5.
- RSA-2048 per-run multiplications: textbook Shor 2n = 4096; Ekerå-Håstad s = 1: 1.5n = 3072
  (Gidney-Ekerå 2019); large tradeoff s: -> n/2 = 1024 group operations per run, s runs on
  independent machines (Ekerå-Håstad 2017) [recalled; verify].
- ECC-256 per-run point additions: ~2 x 256 = 512 (Shor DLP), ~256-300 with tradeoff; one point
  addition ~ 1 inversion (~2 n iterations x adder depth) + ~10 multiplications [A, rough].
- Direct NV-NV gate time 1/J, J = 52.04 MHz nm^3 / r^3 (#19 convention) [N].
- NV optical saturation intensity ~1e5 W/cm^2 [A, order of magnitude: ~0.1-1 mW in a
  diffraction-limited spot].
- Stark shift of the NV ground state: d_par = 0.35 Hz cm/V, d_perp = 17 Hz cm/V (Dolde et al.,
  Nat. Phys. 7, 459 (2011)) [M]; at 1 T only d_par acts to first order.
- Thermal/BOM items are order-of-magnitude assumptions [A], listed in the report, not computed.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

OUT = Path(sys.argv[1])
N_RSA, N_ECC = 2048, 256
ROUNDS = {"60 us": 60e-6, "300 us": 300e-6, "1 ms": 1e-3}
P_TH = 0.01
P_L_TARGET = 1e-12


def distance(p: float) -> int:
    """Smallest odd d with 0.1 (p/p_th)^((d+1)/2) <= target."""
    d = 3
    while 0.1 * (p / P_TH) ** ((d + 1) / 2) > P_L_TARGET:
        d += 2
        if d > 99:
            return 99
    return d


def layers_modmul(n: int, w: int = 5) -> float:
    """Toffoli-depth layers of one n-bit windowed modular multiplication, carry-lookahead adds."""
    lookups = n / w
    return lookups * (2**w + 4 * math.log2(n)) * 1.5


def layers_rsa(mults: float) -> float:
    return mults * layers_modmul(N_RSA)


def layers_ecc(point_adds: float) -> float:
    n = N_ECC
    inversion = 2 * n * 4 * math.log2(n)  # Kaliski-style, one adder depth per iteration [A]
    mults = 10 * layers_modmul(n)
    return point_adds * (inversion + mults)


# 1. runtime per run vs round time, for the depth-optimised circuits
runs = {
    "RSA-2048, textbook Shor (4096 mults)": layers_rsa(4096),
    "RSA-2048, Ekerå-Håstad s=1 (3072 mults, one run)": layers_rsa(3072),
    "RSA-2048, Ekerå-Håstad large s (~1100 mults/run, s~20-30 runs in parallel)": layers_rsa(1100),
    "ECC-256, Shor DLP (512 point adds)": layers_ecc(512),
    "ECC-256, tradeoff (~300 point adds/run)": layers_ecc(300),
}
runtime = {}
for name, layers in runs.items():
    runtime[name] = {"layers": layers}
    for d in (9, 15, 25):
        for rl, tr in ROUNDS.items():
            t = layers * 2 * d * tr
            runtime[name][f"d={d}, t_r={rl}"] = {"s": t, "hours": t / 3600, "days": t / 86400}

# 2. distance and cells per logical qubit vs per-cell error
overhead = {}
for p in (1e-4, 3e-4, 1e-3, 2e-3, 5e-3):
    d = distance(p)
    overhead[f"p={p:g}"] = {"d": d, "cells_per_logical": 2 * d * d,
                            "layer_time_ms_at_60us": 2 * d * 60e-6 * 1e3,
                            "layer_time_ms_at_1ms": 2 * d * 1e-3 * 1e3}

# 3. logical qubits and chip area
# factories: Toffolis per layer ~ 60-100 for RSA (3e9 Toffolis / 5e7 layers), one factory yields
# one state per ~d rounds -> ~2 per layer -> 30-50 factories, ~200 logical qubits each [A]
logical = {"RSA-2048 per chip [A]": {"data": 5_000, "factories": 40 * 200},
           "ECC-256 per chip [A]": {"data": 2_500, "factories": 20 * 200}}
areas = {}
for name, q in logical.items():
    nq = q["data"] + q["factories"]
    for cells_per in (2 * 9 * 9, 2 * 15 * 15, 2 * 25 * 25, 1_000):
        cells = nq * cells_per
        for pitch_nm in (10.0, 20.0, 50.0, 100.0):
            area_mm2 = cells * (pitch_nm * 1e-6) ** 2
            areas[f"{name}; {cells_per} cells/logical; pitch {pitch_nm:.0f} nm"] = {
                "logical_qubits": nq, "cells": cells, "area_mm2": area_mm2,
                "side_um": math.sqrt(area_mm2) * 1e3,
                "laser_W_at_1e5_W_cm2": area_mm2 * 1e-2 * 1e5,
                "readout_bits_per_s_at_60us": cells / 2 / 60e-6,
                "readout_GBps_at_60us": cells / 2 / 60e-6 / 8 / 1e9}

# 4. pitch vs gate time vs round time
pitch_rows = []
for r in (5.0, 7.5, 10.0, 15.0, 20.0, 25.0):
    j = 52.04e6 / r**3
    t_gate = 1.0 / j
    pitch_rows.append({"pitch_nm": r, "J_kHz": j / 1e3, "t_gate_us": t_gate * 1e6,
                       "four_gates_us": 4 * t_gate * 1e6,
                       "next_nearest_J_over_J": (1 / math.sqrt(2) ** 3),
                       "second_neighbour_J_over_J": 1 / 8})

# 5. Stark-shift addressing at 1 T
stark = {}
for pitch_nm in (20.0, 50.0):
    for volts in (0.2, 1.0):
        e_v_cm = volts / (pitch_nm * 1e-7)
        stark[f"{volts} V across {pitch_nm:.0f} nm"] = {
            "E_V_per_cm": e_v_cm, "shift_parallel_kHz": 0.35 * e_v_cm / 1e3,
            "shift_perp_MHz_if_zero_field": 17 * e_v_cm / 1e6,
            "below_diamond_breakdown_1e7_V_cm": e_v_cm < 1e7}

# 6. thermal: LN2 boil-off from laser + control heat
ln2 = {f"{p} W": {"litres_per_hour": p * 3600 / 161e3} for p in (1, 10, 30, 100)}  # 161 kJ/L

out = {"runtime_per_run": runtime, "distance_and_overhead": overhead, "chip_area": areas,
       "pitch_gate_time": pitch_rows, "stark_addressing_1T": stark, "ln2_boiloff": ln2}
OUT.write_text(json.dumps(out, indent=1))

print("runtime per run (depth-optimised), days:")
for name, r in runtime.items():
    print(f"  {name}: layers {r['layers']:.2e}")
    for d in (9, 15, 25):
        print("     d=%2d: " % d + "  ".join(
            f"{rl}: {r[f'd={d}, t_r={rl}']['days']:.2f} d" for rl in ROUNDS))
print("\ndistance and overhead:")
for k, v in overhead.items():
    print(f"  {k}: d {v['d']}, cells/logical {v['cells_per_logical']}, layer "
          f"{v['layer_time_ms_at_60us']:.1f} ms @60us / {v['layer_time_ms_at_1ms']:.0f} ms @1ms")
print("\nchip area (selected):")
for k, v in areas.items():
    if ("pitch 20 nm" in k or "pitch 50 nm" in k) and ("450" in k or "1000" in k):
        print(f"  {k}: {v['logical_qubits']} logical, {v['cells']:.1e} cells, "
              f"{v['area_mm2']:.3f} mm2 ({v['side_um']:.0f} um side), laser {v['laser_W_at_1e5_W_cm2']:.1f} W, "
              f"readout {v['readout_GBps_at_60us']:.1f} GB/s")
print("\npitch vs gate time:")
for r in pitch_rows:
    print(f"  {r['pitch_nm']:4.1f} nm: J {r['J_kHz']:7.1f} kHz, gate {r['t_gate_us']:6.1f} us, "
          f"four gates {r['four_gates_us']:7.1f} us")
print("\nStark addressing at 1 T:")
for k, v in stark.items():
    print(f"  {k}: E {v['E_V_per_cm']:.1e} V/cm, parallel shift {v['shift_parallel_kHz']:.0f} kHz "
          f"(perp. would be {v['shift_perp_MHz_if_zero_field']:.1f} MHz at zero field)")
print("\nLN2 boil-off:", {k: f"{v['litres_per_hour']:.2f} L/h" for k, v in ln2.items()})
