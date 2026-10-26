"""Materials Project screen: host crystals for spin defects that could stay coherent when warm.

Descriptors (all computed from Materials Project data; a heuristic screen, not evidence about any
defect):
- band gap (PBE; semi-local DFT underestimates gaps by ~30-40 %, so the cut is 2.0 eV PBE);
- stability: energy above hull <= 0.12 eV/atom (keeps metastable diamond, 0.11 in MP);
- non-magnetic, light / closed-shell elements only (weak spin-orbit, no paramagnetic ions);
- Debye temperature from the elastic moduli (Anderson 1963): a stiff lattice has fewer thermal
  phonons at 200-300 K, the main drivers of spin-lattice relaxation (T1);
- nuclear bath purifiable: every element has a spin-0 stable isotope (even Z, except Be), so
  isotope engineering can remove the nuclear bath; Kanai et al. (2022) bath-limited T2 at
  natural abundance where the isotope table covers the elements.
The API key is read from MP_API_KEY by the repository client and is never printed.
"""

from __future__ import annotations

import json
import math
import sys

from alphaqchip.databases.materials_project import BASE_URL, MaterialsProjectClient
from alphaqchip.spin.bath_scaling import bath_t2

OUT = sys.argv[1]
ALLOWED = (
    "H Li Be B C N O F Na Mg Al Si P S Cl K Ca Ti Zn Ga Ge Se Sr Zr".split()
)
Z = {
    "H": 1, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Na": 11, "Mg": 12,
    "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "K": 19, "Ca": 20, "Ti": 22, "Zn": 30,
    "Ga": 31, "Ge": 32, "Se": 34, "Sr": 38, "Zr": 40,
}
ALL = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu",
]
EXCLUDE = [e for e in ALL if e not in ALLOWED]
H_OVER_KB = 4.799243e-11  # K s (CODATA h / k_B)


def debye(doc):
    k = (doc.get("bulk_modulus") or {}).get("vrh")
    g = (doc.get("shear_modulus") or {}).get("vrh")
    rho = doc.get("density")
    if not k or not g or not rho or k <= 0 or g <= 0:
        return None
    rho_si = rho * 1000.0
    vt = math.sqrt(g * 1e9 / rho_si)
    vl = math.sqrt((k + 4.0 * g / 3.0) * 1e9 / rho_si)
    vm = ((2.0 / vt**3 + 1.0 / vl**3) / 3.0) ** (-1.0 / 3.0)
    n = doc["nsites"] / (doc["volume"] * 1e-30)
    return H_OVER_KB * (3.0 * n / (4.0 * math.pi)) ** (1.0 / 3.0) * vm


def purifiable(elements):
    return all(Z[e] % 2 == 0 and e != "Be" for e in elements)


client = MaterialsProjectClient()
fields = (
    "material_id,formula_pretty,elements,band_gap,energy_above_hull,density,volume,nsites,"
    "total_magnetization,bulk_modulus,shear_modulus,theoretical,symmetry"
)
docs, skip = [], 0
while True:
    params = {
        "band_gap_min": 2.0,
        "energy_above_hull_max": 0.12,
        "total_magnetization_max": 0.01,
        "nelements_max": 3,
        "_fields": fields,
        "_limit": 1000,
        "_skip": skip,
    }
    body = client.http.get(f"{BASE_URL}/materials/summary/", params, headers=client._headers()).json()
    batch = body.get("data", [])
    docs += batch
    if len(batch) < 1000:
        break
    skip += 1000

rows = []
docs = [d for d in docs if all(e in ALLOWED for e in d.get("elements", []))]
for d in docs:
    td = debye(d)
    if td is None:
        continue
    el = d["elements"]
    dens = {}
    # element number densities from the cell (formula -> counts via density is not needed:
    # use nsites and the reduced formula's element fractions)
    formula = d["formula_pretty"]
    rows.append(
        {
            "material_id": d["material_id"],
            "formula": formula,
            "elements": el,
            "band_gap_pbe_eV": d.get("band_gap"),
            "e_hull_eV_atom": d.get("energy_above_hull"),
            "theta_D_K": td,
            "purifiable": purifiable(el),
            "spacegroup": (d.get("symmetry") or {}).get("symbol"),
            "theoretical": d.get("theoretical"),
            "nsites": d.get("nsites"),
            "volume": d.get("volume"),
        }
    )
# Kanai bath T2 at natural abundance where every element has isotope data (computed from the
# composition: element densities from formula counts per cell)
import re
for r in rows:
    counts = {}
    for sym, num in re.findall(r"([A-Z][a-z]?)(\d*)", r["formula"]):
        counts[sym] = counts.get(sym, 0) + (int(num) if num else 1)
    per_fu = sum(counts.values())
    n_fu = r["nsites"] / per_fu
    vol_cm3 = r["volume"] * 1e-24
    dens = {s: c * n_fu / vol_cm3 for s, c in counts.items()}
    try:
        b = bath_t2(dens)
        r["bath_T2_ms_natural"] = b.t2_s * 1e3
        r["bath_dilute"] = b.dilute
    except KeyError:
        r["bath_T2_ms_natural"] = None
        r["bath_dilute"] = None

rows.sort(key=lambda r: -r["theta_D_K"])
json.dump({"n_queried": len(docs), "n_with_elastic": len(rows), "rows": rows}, open(OUT, "w"), indent=1)
print(f"queried {len(docs)} wide-gap stable light-element materials; {len(rows)} with elastic data")
print("top purifiable hosts by Debye temperature:")
seen = set()
for r in rows:
    if not r["purifiable"] or r["formula"] in seen:
        continue
    seen.add(r["formula"])
    t2 = "-" if r["bath_T2_ms_natural"] is None else f"{r['bath_T2_ms_natural']:.3g} ms"
    print(f"  {r['formula']:10s} {r['spacegroup'] or '':10s} theta_D {r['theta_D_K']:6.0f} K  gap(PBE) {r['band_gap_pbe_eV']:.2f} eV  e_hull {r['e_hull_eV_atom']:.3f}  bath T2 {t2}  {r['material_id']}")
    if len(seen) >= 25:
        break
print("top NON-purifiable (stiff but nuclear-spin-dense) hosts:")
seen = set()
for r in rows:
    if r["purifiable"] or r["formula"] in seen:
        continue
    seen.add(r["formula"])
    print(f"  {r['formula']:10s} theta_D {r['theta_D_K']:6.0f} K  gap(PBE) {r['band_gap_pbe_eV']:.2f} eV")
    if len(seen) >= 12:
        break
