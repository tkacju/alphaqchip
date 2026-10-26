"""Alternatives discovery (2026-10-25): numbers behind outputs/2026-10-25_alternatives-discovery.md.

1. Molecular-wire spec: the T1 and bath T2 a chain needs for a link error of 10 % (the network
   threshold) or 5 % (2x margin), from the PR #19 link model (scripts/nearrt_ladder.py,
   link_error), generalised only in the T1 law and checked against the original.
2. Wire candidates: N@C60-C9H8O (#19 law) and COF radicals (T1 > 300 us at 298 K,
   arXiv:2506.03529, with the same T^2.2 law assumed).
3. Nuclear bath of a COF host (Kanai 2022 law, alphaqchip.spin.bath_scaling.bath_t2).
4. Wire-less NV cells: direct NV-NV dipolar gates against NV coherence.
5. Dark-spin-chain links (Yao et al., Nat. Commun. 3, 800 (2012)): implanted P1 chains.
6. NV cells with brighter readout (#19 class_c_opt), the other half of the temperature cap.
7. Thermal photon occupation: why warm chip-to-chip links must be optical.

Tags: [M] measured (reference), [N] computed here, [A] assumption.
Run from the AlphaQChip checkout (QChipAlpha-verify):
    PYTHONPATH=src ../QChipAlpha/.venv/bin/python <this file> <out.json>
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import constants

from alphaqchip.arch.hybrid import molecule_t1
from alphaqchip.spin import nv_relaxation
from alphaqchip.spin.bath_scaling import bath_t2

_spec = importlib.util.spec_from_file_location("nearrt_ladder", Path("scripts/nearrt_ladder.py"))
ladder = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ladder)

OUT = Path(sys.argv[1])
J_NM3_HZ = 52.04e6  # electron-electron point dipole, in-plane, as in ladder.link_error
TEMPS = np.arange(20.0, 400.0 + 0.25, 0.5)  # T1 laws used here hold above 20 K
T2_BATH_DEUTERATED = 2e-3  # [A] the #19 deuterated-matrix value
GEOMETRIES = [(50.0, 2.0), (100.0, 2.0), (50.0, 3.0), (100.0, 3.0)]  # (length, spacing) nm
LINK_THRESH, LINK_MARGIN = 0.10, 0.05


def t1_law(t1_ref: float, t_ref: float, exponent: float = 2.2):
    return lambda t_k: t1_ref * (t_ref / t_k) ** exponent


def link_time(length_nm: float, spacing_nm: float) -> float:
    """Global ABAB control: three controlled operations of ~1/J per hop (as in #19)."""
    return (length_nm / spacing_nm) * 3.0 / (J_NM3_HZ / spacing_nm**3)


def link_error(t_k: float, length_nm: float, spacing_nm: float, t2_bath: float, t1) -> float:
    t2e = min(t2_bath, (2.0 / 3.0) * t1(t_k))
    return 1.0 - math.exp(-link_time(length_nm, spacing_nm) / t2e)


def max_temperature(err, thresh: float) -> float | None:
    ok = [float(t) for t in TEMPS if err(float(t)) <= thresh]
    return max(ok) if ok else None


# 0. the generalised model reproduces the #19 link model exactly
check = []
for length, a, t2b in ((100.0, 3.0, 2e-3), (50.0, 3.0, 2e-3), (100.0, 2.0, 2e-3),
                       (100.0, 3.0, 16.7e-6)):
    for t in ladder.TEMPS[ladder.TEMPS >= 20]:
        mine = link_error(float(t), length, a, t2b, molecule_t1)
        ref = ladder.link_error(float(t), length, a, t2b)
        check.append(abs(mine - ref))
assert max(check) < 1e-12, max(check)

# 1. wire spec at 295 K
spec_rows = []
for length, a in GEOMETRIES:
    t = link_time(length, a)
    row = {"length_nm": length, "spacing_nm": a, "link_time_us": t * 1e6}
    for tag, thr in (("10pct", LINK_THRESH), ("5pct", LINK_MARGIN)):
        t2e = t / -math.log(1.0 - thr)
        row[f"T2e_needed_us_{tag}"] = t2e * 1e6
        row[f"T1_needed_at_295K_us_{tag}"] = 1.5 * t2e * 1e6
    spec_rows.append(row)

# 3. COF-5 nuclear bath (computed before 2 because the wire candidates use it)
# COF-5: C9H4BO2 per boron; hexagonal P6/mmm, a = 29.7 A, c = 3.46 A, 6 formula units per cell
# [A: cell as reported by Cote et al., Science 310, 1166 (2005), quoted from memory]
cell_cm3 = (math.sqrt(3.0) / 2.0) * 29.7**2 * 3.46 * 1e-24
n_fu = 6.0 / cell_cm3
density_g_cm3 = n_fu * (9 * 12.011 + 4 * 1.008 + 10.81 + 2 * 15.999) / constants.Avogadro
dens = {"C": 9 * n_fu, "H": 4 * n_fu, "B": n_fu, "O": 2 * n_fu}
deut = {"H": {2: 0.99, 1: 0.01}}  # [A] 99 % deuteration
c12 = {"C": {12: 0.999, 13: 0.001}}  # [A] 99.9 % 12C
bath_cases = {
    "COF-5 as made (1H, 10B/11B, 13C)": (dens, None),
    "COF-5 deuterated": (dens, deut),
    "deuterated, boron-free analogue (proxy: B removed)": ({k: v for k, v in dens.items()
                                                            if k != "B"}, deut),
    "deuterated, boron-free, 12C": ({k: v for k, v in dens.items() if k != "B"},
                                    {**deut, **c12}),
}
cof_bath = {}
for name, (d, ab) in bath_cases.items():
    b = bath_t2(d, ab)
    cof_bath[name] = {"T2_us": b.t2_s * 1e6, "limiting": b.limiting, "dilute": b.dilute,
                      "terms_us": {t.label: t.t2_s * 1e6 for t in b.terms}}

# 3b. cross-check of the #19 "deuterated matrix, 2 ms" assumption with the same law
# fcc C60, a = 14.17 A, 4 molecules per cell [A: standard room-temperature value, from memory];
# toluene-d8 glass, 0.943 g/cm3 [A: liquid density], C7D8
n_c60 = 4.0 / (14.17e-8) ** 3
n_tol = 0.943 / (7 * 12.011 + 8 * 2.014) * constants.Avogadro
matrix_cases = {
    "C60 host (proton-free, natural 13C)": ({"C": 60 * n_c60}, None),
    "toluene-d8 glass (99 % D)": ({"C": 7 * n_tol, "H": 8 * n_tol}, deut),
}
matrix_bath = {}
for name, (d, ab) in matrix_cases.items():
    b = bath_t2(d, ab)
    matrix_bath[name] = {"T2_us": b.t2_s * 1e6, "limiting": b.limiting, "dilute": b.dilute}
# the N@C60 link at 77 K (the go-plan design point) for each host bath
baths_77k = {"C60 host": matrix_bath["C60 host (proton-free, natural 13C)"]["T2_us"],
             "deuterated boron-free COF": cof_bath[
                 "deuterated, boron-free analogue (proxy: B removed)"]["T2_us"],
             "deuterated COF-5": cof_bath["COF-5 deuterated"]["T2_us"],
             "toluene-d8 glass (outside fitted range)": matrix_bath[
                 "toluene-d8 glass (99 % D)"]["T2_us"]}
links_77k = {name: {f"{length:.0f}/{a:.0f}": link_error(77.0, length, a, t2 * 1e-6, molecule_t1)
                    for length, a in GEOMETRIES} for name, t2 in baths_77k.items()}

# 2. wire candidates
nc60 = molecule_t1
cof = t1_law(300e-6, 298.0)  # [M] lower bound at 298 K; [A] same T^2.2 law as N@C60
candidates = {
    "N@C60-C9H8O, deuterated matrix (#19)": (nc60, T2_BATH_DEUTERATED),
    "COF radical (T1 lower bound), bath 2 ms like #19": (cof, T2_BATH_DEUTERATED),
    "COF radical, COF-5 as made": (cof, cof_bath["COF-5 as made (1H, 10B/11B, 13C)"]["T2_us"]
                                   * 1e-6),
    "COF radical, deuterated COF-5": (cof, cof_bath["COF-5 deuterated"]["T2_us"] * 1e-6),
    "COF radical, deuterated boron-free": (
        cof, cof_bath["deuterated, boron-free analogue (proxy: B removed)"]["T2_us"] * 1e-6),
}
wires = {}
for name, (t1, t2b) in candidates.items():
    per_geom = []
    for length, a in GEOMETRIES:
        err = lambda tk, length=length, a=a, t1=t1, t2b=t2b: link_error(tk, length, a, t2b, t1)
        per_geom.append({"length_nm": length, "spacing_nm": a,
                         "error_at_295K": err(295.0),
                         "max_T_K_at_10pct": max_temperature(err, LINK_THRESH),
                         "max_T_K_at_5pct": max_temperature(err, LINK_MARGIN)})
    wires[name] = {"T1_at_295K_us": t1(295.0) * 1e6, "T2_bath_us": t2b * 1e6,
                   "geometries": per_geom}

# 4. wire-less NV cells: direct dipolar gates, t = 1/J (one controlled operation, #19 convention)
t2_cases = {
    "77 K, T2 0.6 s (Bar-Gill 2013, ensemble, DD) [M]": 0.6,
    "77 K, bound 2 T1 [M T1]": 2.0 * nv_relaxation.t1(77.0),
    "295 K, bound 2 T1 [M T1]": 2.0 * nv_relaxation.t1(295.0),
    "295 K, 1 ms [A]": 1e-3,
}
direct = []
for r in (5.0, 7.5, 10.0, 15.0, 20.0, 25.0):
    j = J_NM3_HZ / r**3
    row = {"r_nm": r, "J_kHz": j / 1e3, "t_gate_us": 1e6 / j}
    for name, t2 in t2_cases.items():
        row[name] = 1.0 - math.exp(-(1.0 / j) / t2)
    direct.append(row)

# 5. dark-spin-chain links (Yao 2012 design values: P1 spacing 16-20 nm, registers 100-500 nm)
dscb = []
for length in (100.0, 500.0):
    for a in (16.0, 20.0):
        t = link_time(length, a)
        dscb.append({"length_nm": length, "spacing_nm": a, "hops": length / a,
                     "link_time_ms": t * 1e3,
                     "chain_T2_needed_ms_10pct": t / -math.log(0.9) * 1e3})
nv_t1 = {f"{t:.0f} K": nv_relaxation.t1(t) for t in (77.0, 150.0, 200.0, 295.0)}

# 6. NV cells: how bright must readout be for the cells to close at 295 K?
cells = {}
cell_temps = np.arange(77.0, 350.0 + 0.5, 1.0)
for field in (1.0, 3.0):
    for photons in (0.3, 3.0, 30.0, 300.0):
        f = lambda tk, p=photons, b=field: ladder.class_c_opt(tk, p, b, 2.0)["error"]
        ok = [float(t) for t in cell_temps if f(float(t)) <= ladder.THRESH_CELL]
        cells[f"k=2, {field:.0f} T, {photons:g} photons/shot"] = {
            "error_at_295K": f(295.0), "max_T_K": max(ok) if ok else None}

# 7. thermal photons
h, kb = constants.h, constants.k
photons_occ = {}
for label, freq in (("5 GHz microwave", 5e9), ("637 nm (NV ZPL)", 470.6e12),
                    ("1550 nm (telecom)", 193.4e12)):
    occ = {}
    for t in (0.02, 4.0, 10.0, 77.0, 295.0):
        x = h * freq / (kb * t)
        # Bose-Einstein occupation; for x > 50 it is exp(-x), given as log10 to avoid underflow
        occ[f"{t:g} K"] = 1.0 / math.expm1(x) if x < 50 else f"1e{-x / math.log(10):.0f}"
    photons_occ[label] = occ

out = {"check_vs_PR19_link_model_max_abs_diff": max(check),
       "wire_spec_295K": spec_rows,
       "wire_candidates": wires,
       "cof5_bath": {"cell_cm3": cell_cm3, "density_g_cm3": density_g_cm3,
                     "number_density_cm3": dens, "cases": cof_bath},
       "matrix_bath_crosscheck": matrix_bath,
       "nc60_link_error_77K_by_host_bath": links_77k,
       "direct_nv_coupling": direct,
       "dark_spin_chain_links": dscb, "nv_T1_s": nv_t1,
       "nv_cells_brighter_readout": cells,
       "thermal_photon_occupation": photons_occ}
OUT.write_text(json.dumps(out, indent=1))

print(f"check vs #19 link model: max |diff| = {max(check):.1e}")
print("\nwire spec at 295 K (T2e and T1 needed):")
for r in spec_rows:
    print(f"  {r['length_nm']:.0f} nm @ {r['spacing_nm']:.0f} nm: link {r['link_time_us']:.1f} us;"
          f" 10 %: T1 >= {r['T1_needed_at_295K_us_10pct']:.0f} us;"
          f" 5 %: T1 >= {r['T1_needed_at_295K_us_5pct']:.0f} us")
print(f"\nCOF-5 cell {cell_cm3:.3e} cm3, density {density_g_cm3:.3f} g/cm3")
for name, c in cof_bath.items():
    print(f"  {name}: T2 {c['T2_us']:.1f} us (limited by {c['limiting']})")
print("matrix cross-check of the #19 2 ms assumption:")
for name, c in matrix_bath.items():
    print(f"  {name}: T2 {c['T2_us']:.1f} us (limited by {c['limiting']}; "
          f"inside fitted range: {c['dilute']})")
print("N@C60 link error at 77 K by host bath (length/spacing nm):")
for name, errs in links_77k.items():
    print(f"  {name}: " + ", ".join(f"{g}: {e:.3f}" for g, e in errs.items()))
print("\nwire candidates: error at 295 K / max T at 10 % / max T at 5 %")
for name, w in wires.items():
    cells_txt = "; ".join(
        f"{g['length_nm']:.0f}/{g['spacing_nm']:.0f}: {g['error_at_295K']:.3f}/"
        f"{g['max_T_K_at_10pct']}/{g['max_T_K_at_5pct']}" for g in w["geometries"])
    print(f"  {name} (T1 295 K {w['T1_at_295K_us']:.0f} us, bath {w['T2_bath_us']:.0f} us): "
          f"{cells_txt}")
print("\ndirect NV-NV dipolar gates (error per gate):")
for r in direct:
    errs = ", ".join(f"{k.split(' [')[0]}: {v:.1e}" for k, v in r.items()
                     if k not in ("r_nm", "J_kHz", "t_gate_us"))
    print(f"  {r['r_nm']:4.1f} nm  J {r['J_kHz']:7.2f} kHz  t {r['t_gate_us']:7.1f} us  {errs}")
print("\ndark-spin-chain links:")
for r in dscb:
    print(f"  {r['length_nm']:.0f} nm @ {r['spacing_nm']:.0f} nm: {r['hops']:.1f} hops, "
          f"{r['link_time_ms']:.2f} ms; chain T2 >= {r['chain_T2_needed_ms_10pct']:.1f} ms")
print("  NV T1 (s):", {k: f"{v:.3g}" for k, v in nv_t1.items()})
print("\nNV cells (threshold 0.82 %):")
for k, v in cells.items():
    print(f"  {k}: error at 295 K {v['error_at_295K']:.2e}, max T {v['max_T_K']}")
print("\nthermal photon occupation:")
for k, v in photons_occ.items():
    print(f"  {k}: " + ", ".join(f"{t}: {n:.2g}" if isinstance(n, float) else f"{t}: {n}"
                                 for t, n in v.items()))
