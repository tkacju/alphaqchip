"""The 300 K NV-13C no-go with ab initio hyperfine tensors and every lattice site.

Phases III-IV used point-dipole tensors and excluded every site closer than 0.7 nm, where the
point dipole fails, and then stated the no-go for the 257 symmetric orbits of the data window.
This module rebuilds the site table from the DFT spin density
(:mod:`alphaqchip.quantum_chemistry.nv_cluster`):

- cluster atoms: the full DFT tensor (Fermi contact + spin-dipolar);
- every other site to 2.5 nm: the dipolar tensor of the DFT spin density by quadrature, with no
  contact term (it decays exponentially; ``contact_bound_hz`` bounds what is left);

and re-applies the Phase IV tests to every symmetric orbit, near sites included:

1. the interaction bound t >= 1 / (2 A_eff) (SQ) or 1 / (4 A_eff) (DQ) for any local control,
   with the T1 floor at that time against the per-gate budget 2.5e-4
   (:func:`alphaqchip.phase4.nv_control.t1_floor`, T1(T) from the Cambria fit);
2. the readout leakage of the pair per Phase III readout block (200 repetitions, k = 5e7),
   from the exact level-resolved channel (:func:`alphaqchip.phase3.nv_optics.readout_memory`)
   with the DFT tensors, at 0.5, 1 and 3 T, against the same budget.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.phase3 import lattice_pairs as lp
from alphaqchip.phase3 import nv_optics as o
from alphaqchip.phase4 import nv_control as nc4
from alphaqchip.quantum_chemistry import nv_cluster as ncl
from alphaqchip.spin import nv_relaxation
from alphaqchip.spin.nv_dd_gates import diamond_sites
from alphaqchip.spin.registers import GAMMA_N, point_dipole_tensor

FloatArray = npt.NDArray[np.float64]
BUDGET = 2.5e-4
BLOCK = o.ReadoutBlock(repetitions=200, t_laser=1.0e-6, t_wait=0.5e-6, t_mw=1.0e-6)


@dataclass
class AbInitioSites:
    positions_nm: FloatArray  # (n, 3), NV frame
    tensors_hz: FloatArray  # (n, 3, 3), H = S . A . I
    point_dipole_hz: FloatArray  # (n, 3, 3)
    source: npt.NDArray[np.str_]  # "dft" (cluster atom) or "dipolar" (spin-density quadrature)
    orbit: npt.NDArray[np.int64]
    method: str
    contact_envelope: dict[str, float]
    resolved: npt.NDArray[np.bool_]  # DFT site in the cluster interior, or quadrature far enough

    def a_zz(self) -> FloatArray:
        return np.asarray(self.tensors_hz[:, 2, 2])

    def a_perp(self) -> FloatArray:
        return np.asarray(np.hypot(self.tensors_hz[:, 2, 0], self.tensors_hz[:, 2, 1]))

    def r_nm(self) -> FloatArray:
        return np.asarray(np.linalg.norm(self.positions_nm, axis=1))

    def contact_bound_hz(self) -> FloatArray:
        """Upper envelope of the neglected contact term at quadrature sites (0 at DFT sites)."""
        env = self.contact_envelope
        out = env["a0_hz"] * np.exp(-self.r_nm() / env["lambda_nm"])
        return np.where(self.source == "dft", 0.0, out)


def build_sites(dft_json: Path, grid_npz: Path, radius_nm: float = 2.5,
                match_tol_nm: float = 0.03, quad_min_r_nm: float = 0.6,
                quad_min_atom_nm: float = 0.2, boundary_nm: float = 0.1) -> AbInitioSites:
    """``resolved`` marks sites whose tensor is trustworthy: DFT sites at least ``boundary_nm``
    inside the outermost carbon shell, and quadrature sites at least ``quad_min_r_nm`` from the
    vacancy and ``quad_min_atom_nm`` from every cluster atom (capping hydrogens included). Between
    those, a lattice site sits next to the cluster surface, where the integration kernel 1/x^3
    meets the spin density of the caps and the site's own local spin density is unknown."""
    d = json.loads(Path(dft_json).read_text())
    g = np.load(grid_npz)
    grid = ncl.SpinGrid(np.asarray(g["coords"]), np.asarray(g["weighted_rho"]),
                        float(g["two_s"]))
    pts = np.asarray(diamond_sites(radius_nm))
    gam = GAMMA_N["13C"]
    dft = [s for s in d["sites"] if s["symbol"] == "C"]
    dft_pos = np.array([s["position_nm"] for s in dft])
    tens = np.empty((len(pts), 3, 3))
    src = np.empty(len(pts), dtype="<U8")
    used = np.zeros(len(pts), dtype=bool)
    # lattice positions are ideal; the relaxed core atoms are matched within match_tol
    for s, p in zip(dft, dft_pos, strict=True):
        k = int(np.argmin(np.linalg.norm(pts - p, axis=1)))
        if np.linalg.norm(pts[k] - p) <= match_tol_nm:
            tens[k] = np.asarray(s["tensor_hz"])
            src[k] = "dft"
            used[k] = True
    rest = np.flatnonzero(~used)
    tens[rest] = ncl.dipolar_by_quadrature(grid, pts[rest], gam)
    src[rest] = "dipolar"
    pd = np.array([point_dipole_tensor(p, ncl.G_E, gam) for p in pts])
    r_pts = np.linalg.norm(pts, axis=1)
    r_outer = float(np.max(np.linalg.norm(dft_pos, axis=1)))
    if "atoms_nm" in g.files:
        atoms_nm = np.asarray(g["atoms_nm"])
    else:  # the cluster is deterministic: rebuild it (ideal positions, capping H included)
        atoms_nm = ncl.nv_cluster(float(d["radius_A"])).positions / 10.0
    d_atom = np.min(np.linalg.norm(pts[:, None, :] - atoms_nm[None, :, :], axis=2), axis=1)
    resolved = np.where(src == "dft", r_pts <= r_outer - boundary_nm + 1e-9,
                        (r_pts >= quad_min_r_nm) & (d_atom >= quad_min_atom_nm))
    tensors = [ncl.SiteTensor(i, s["symbol"], tuple(s["position_nm"]), s["a_iso_hz"],
                              tuple(map(tuple, s["tensor_hz"])), tuple(map(tuple,
                              s["point_dipole_hz"]))) for i, s in enumerate(dft)]
    env = ncl.contact_envelope(tensors)
    orbit = lp.c3v_orbits(pts)
    return AbInitioSites(pts, tens, pd, src, orbit, d["method"] + f"; {d['cluster']}", env,
                         np.asarray(resolved))


def orbit_rows(sites: AbInitioSites, r_max_nm: float = 2.5) -> list[dict[str, Any]]:
    """One row per C3v orbit of size >= 2 within r_max: mean couplings, their spread inside the
    orbit (a symmetry check of the DFT), and the point-dipole values."""
    rows = []
    a_zz, a_perp, r = sites.a_zz(), sites.a_perp(), sites.r_nm()
    pd = sites.point_dipole_hz
    cb = sites.contact_bound_hz()
    for ob in np.unique(sites.orbit):
        idx = np.flatnonzero(sites.orbit == ob)
        if len(idx) < 2 or r[idx[0]] > r_max_nm:
            continue
        rows.append({
            "orbit": int(ob), "size": len(idx), "sites": idx.tolist(),
            "r_nm": float(r[idx[0]]), "source": str(sites.source[idx[0]]),
            "a_zz_hz": float(np.mean(a_zz[idx])), "a_perp_hz": float(np.mean(a_perp[idx])),
            "symmetry_spread_hz": float(max(np.ptp(a_zz[idx]), np.ptp(a_perp[idx]))),
            "pd_a_zz_hz": float(pd[idx[0], 2, 2]),
            "pd_a_perp_hz": float(math.hypot(pd[idx[0], 2, 0], pd[idx[0], 2, 1])),
            "contact_bound_hz": float(cb[idx[0]]),
            "resolved": bool(np.all(sites.resolved[idx])),
        })
    return rows


def gate_floor(a_zz: float, a_perp: float, temperature_k: float = 300.0,
               double_quantum: bool = False) -> dict[str, float]:
    t1 = nv_relaxation.t1(temperature_k)
    t_min = nc4.interaction_bound(a_zz, a_perp, double_quantum)
    return {"t_min_s": t_min, "floor": nc4.t1_floor(t_min, t1, double_quantum=double_quantum),
            "t1_s": t1}


def pair_leakage(sites: AbInitioSites, i: int, j: int, field_t: float,
                 excitation: float = 5e7) -> dict[str, float]:
    """Phase III readout memory of the pair (i, j) with ab initio tensors, both readout
    branches averaged."""
    nuc = []
    for k in (i, j):
        x, y, z = (float(v) for v in sites.positions_nm[k])
        nuc.append(o.Nucleus((x, y, z), "13C", tuple(map(tuple, sites.tensors_hz[k].tolist()))))
    res = o.readout_memory(nuc, o.Field(field_t), o.ChargeCycle(excitation=excitation), BLOCK, 1)
    keys = [k for k in res["flip"] if k != "phase_rad"]
    return {k: 0.5 * (res["flip"][k] + res["no_flip"][k]) for k in keys}


def point_dipole_error(sites: AbInitioSites) -> dict[str, list[float]]:
    """|A_dft - A_pd| / |A_dft| (Frobenius) per site, for the distance plot."""
    diff = np.linalg.norm(sites.tensors_hz - sites.point_dipole_hz, axis=(1, 2))
    ref = np.linalg.norm(sites.tensors_hz, axis=(1, 2))
    return {"r_nm": sites.r_nm().tolist(), "rel_error": (diff / ref).tolist(),
            "source": sites.source.tolist()}
