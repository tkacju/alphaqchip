"""Protected 13C pairs on real diamond lattice sites around an NV centre (Phase III, Part A5).

**Sites.** Carbon positions come from ``alphaqchip.spin.nv_dd_gates.diamond_sites`` (NV frame,
z along [111]). Each site gets the point-dipole hyperfine tensor of the electron spin centred on
the vacancy (``alphaqchip.spin.registers.point_dipole_tensor``). This is valid beyond about
0.6-0.7 nm. Closer sites need Fermi-contact and spin-density corrections and are excluded
(``r_min``).

**Symmetry.** The C3v point group maps sites onto orbits (3 or 6 sites) with identical A_zz and
|A_perp| and azimuths rotated by 120 degrees (and mirrored). Two nuclei in one orbit form an
exactly symmetric pair when the field lies along the NV axis.

**A pair is useful when:**
1. its axial couplings match: |dA_zz| small, so the logical phase under electron jumps is small
   (the protection);
2. it can be driven: the data window for gate speed is |A_perp| >= a few kHz; and
3. for the phase-flip code's controlled-X_L = CX_a CX_b, one DD sequence must rotate both
   members by the same conditional angle. That needs matched |A_perp| as well, which exact
   orbit partners have.

For Z-type operations an asymmetry is needed; that is the tradeoff (``alphaqchip.phase3.
pair_control``).

**Yield.** Natural abundance c = 1.1 %. P(an orbit of size s holds >= 2 13C) = 1 - (1 - c)^s -
s c (1 - c)^(s - 1). Registers needing several pairs are estimated by Monte Carlo occupation.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.spin.nv_dd_gates import diamond_sites
from alphaqchip.spin.registers import GAMMA_N, point_dipole_tensor

FloatArray = npt.NDArray[np.float64]


@dataclass(frozen=True)
class SiteTable:
    positions_nm: FloatArray  # (n, 3)
    a_zz: FloatArray  # Hz
    a_perp: FloatArray  # Hz
    azimuth: FloatArray  # rad, direction of (A_zx, A_zy)
    orbit: npt.NDArray[np.int64]  # orbit index (identical A_zz, |A_perp|, |r|)

    def __len__(self) -> int:
        return len(self.a_zz)


def site_table(radius_nm: float = 2.5, r_min_nm: float = 0.7) -> SiteTable:
    pts = diamond_sites(radius_nm)
    r = np.linalg.norm(pts, axis=1)
    pts = pts[r >= r_min_nm]
    tens = np.array([point_dipole_tensor(p, 2.003, GAMMA_N["13C"]) for p in pts])
    a_zz = tens[:, 2, 2]
    a_x, a_y = tens[:, 2, 0], tens[:, 2, 1]
    a_perp = np.hypot(a_x, a_y)
    az = np.arctan2(a_y, a_x)
    return SiteTable(pts, a_zz, a_perp, az, c3v_orbits(pts))


def c3v_operations() -> list[FloatArray]:
    """The six C3v operations in the NV frame: rotations by 0, 120, 240 degrees about z, and the
    same composed with the mirror x -> -x (the NV frame's x axis, [1,-1,0], is the normal of a
    {110} mirror plane containing [111])."""
    ops = []
    for k in range(3):
        a = 2 * math.pi * k / 3
        rot = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0],
                        [0, 0, 1]])
        ops.append(rot)
        ops.append(rot @ np.diag([-1.0, 1.0, 1.0]))
    return ops


def c3v_orbits(pts: FloatArray, tol_nm: float = 1e-4) -> npt.NDArray[np.int64]:
    """Orbit index of every site under C3v (sites mapped onto each other by symmetry). Sites
    whose images fall outside the list (near the radius cut) form partial orbits."""
    from scipy.spatial import cKDTree

    tree = cKDTree(pts)
    orbit = -np.ones(len(pts), dtype=np.int64)
    nxt = 0
    for i in range(len(pts)):
        if orbit[i] >= 0:
            continue
        members = {i}
        for op in c3v_operations():
            d, j = tree.query(op @ pts[i])
            if d < tol_nm:
                members.add(int(j))
        for j in members:
            orbit[j] = nxt
        nxt += 1
    return orbit


def orbit_summary(tab: SiteTable) -> list[dict[str, Any]]:
    out = []
    for o in np.unique(tab.orbit):
        idx = np.where(tab.orbit == o)[0]
        i = int(idx[0])
        out.append({"orbit": int(o), "size": len(idx), "r_nm": float(np.linalg.norm(
            tab.positions_nm[i])), "a_zz_hz": float(tab.a_zz[i]),
            "a_perp_hz": float(tab.a_perp[i]), "sites": idx.tolist()})
    return out


def p_pair_in_orbit(size: int, c: float = 0.011) -> float:
    return 1.0 - (1 - c) ** size - size * c * (1 - c) ** (size - 1)


@dataclass(frozen=True)
class PairCandidate:
    i: int
    j: int
    a_zz: tuple[float, float]
    a_perp: tuple[float, float]
    d_a_zz: float
    perp_ratio: float
    azimuth_diff: float
    separation_nm: float
    same_orbit: bool


def find_pairs(tab: SiteTable, a_zz_window: tuple[float, float] = (5e3, 60e3),
               min_a_perp: float = 5e3, max_d_a_zz: float = 2e3,
               max_perp_ratio: float = 3.0) -> list[PairCandidate]:
    """Pairs with |A_zz| in the window, |A_perp| >= min_a_perp, |dA_zz| <= max_d_a_zz and
    |A_perp| ratio <= max_perp_ratio (both members must be drivable)."""
    ok = np.where((np.abs(tab.a_zz) >= a_zz_window[0]) & (np.abs(tab.a_zz) <= a_zz_window[1])
                  & (tab.a_perp >= min_a_perp))[0]
    out: list[PairCandidate] = []
    for ia, i in enumerate(ok):
        for j in ok[ia + 1:]:
            daz = abs(tab.a_zz[i] - tab.a_zz[j])
            if daz > max_d_a_zz:
                continue
            ratio = max(tab.a_perp[i], tab.a_perp[j]) / min(tab.a_perp[i], tab.a_perp[j])
            if ratio > max_perp_ratio:
                continue
            dphi = (tab.azimuth[i] - tab.azimuth[j] + math.pi) % (2 * math.pi) - math.pi
            out.append(PairCandidate(
                int(i), int(j), (float(tab.a_zz[i]), float(tab.a_zz[j])),
                (float(tab.a_perp[i]), float(tab.a_perp[j])), float(daz), float(ratio),
                float(dphi), float(np.linalg.norm(tab.positions_nm[i] - tab.positions_nm[j])),
                bool(tab.orbit[i] == tab.orbit[j])))
    return out


def pair_yield_mc(tab: SiteTable, pairs: list[PairCandidate], c: float = 0.011,
                  samples: int = 20000, seed: int = 1, need: tuple[int, ...] = (1, 2, 3),
                  exact_only: bool = True) -> dict[str, float]:
    """Fraction of NVs (random occupation at abundance ``c``) holding >= n disjoint usable pairs
    (``exact_only``: same-orbit pairs only), for each n in ``need``."""
    use = [p for p in pairs if (p.same_orbit or not exact_only)]
    rng = np.random.default_rng(seed)
    counts = np.zeros(samples, dtype=int)
    ii = np.array([p.i for p in use], dtype=int)
    jj = np.array([p.j for p in use], dtype=int)
    for s in range(samples):
        occ = rng.random(len(tab)) < c
        hit = occ[ii] & occ[jj]
        if not hit.any():
            continue
        used: set[int] = set()
        n = 0
        for a, b in zip(ii[hit], jj[hit], strict=True):
            if a in used or b in used:
                continue
            used.update((int(a), int(b)))
            n += 1
        counts[s] = n
    return {f">={n}": float(np.mean(counts >= n)) for n in need}
