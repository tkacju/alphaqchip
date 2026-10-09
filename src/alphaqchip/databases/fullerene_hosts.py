"""C60 host crystals from structure databases: cage detection and host descriptors.

A host for N@C60 is a crystal that contains *pristine* C60 cages: 60-atom carbon
cages with no exohedral bond and no atom inside. This module finds them in a
periodic database structure (COD, Materials Project, ... via OPTIMADE) and
describes each host with quantities computed from the structure alone:

* the nearest cage-cage centre distance (the densest possible N@C60 spacing);
* the nuclear spins near a cage (isotope table, natural abundance): the count of
  spin-bearing nuclei within a radius, the nearest one, and the sum of
  a gamma^2 / r^6 over them, a proxy for the bath that a cluster-correlation
  expansion (CCE) then computes;
* elements that can carry electron spin (transition metals, lanthanides). Their
  spin state is not determined from the structure, so such hosts are flagged.

Cage test: carbon atoms are joined by bonds shorter than ``BOND_CC`` angstrom;
a connected cluster is a C60 cage when at least 60 of its atoms lie on a sphere of
radius ``CAGE_RADIUS`` +- ``RADIUS_TOLERANCE`` around the cluster centre and no
cluster atom lies off it. More than 60 sphere atoms means orientational disorder
(split sites). Any other atom bonded to a cage atom makes the cage derivatised
(an adduct or a metal complex), any atom near the centre makes it endohedral.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.materials.isotopes import ISOTOPES, UnknownIsotopeError, natural_abundances

FloatArray = npt.NDArray[np.float64]

CAGE_RADIUS = 3.55  # angstrom, C60 (centre to carbon nucleus)
RADIUS_TOLERANCE = 0.35  # angstrom; split (disordered) sites spread around the sphere
BOND_CC = 1.75  # angstrom
ENDOHEDRAL_RADIUS = 1.8  # angstrom: an atom this close to the centre sits inside the cage
#: bond length cutoffs (angstrom) from a cage carbon to other elements
_EXO_CUTOFF = {"H": 1.25, "B": 1.8, "N": 1.7, "O": 1.7, "F": 1.6, "Si": 2.1, "P": 2.0, "S": 2.0}
_EXO_DEFAULT = 2.45  # heavier main-group atoms and metals (eta-2 coordination ~2.1-2.3)
#: elements whose ions commonly carry an electron spin (d and f blocks)
_SPIN_METALS = frozenset(
    [
        "Sc",
        "Ti",
        "V",
        "Cr",
        "Mn",
        "Fe",
        "Co",
        "Ni",
        "Cu",
        "Y",
        "Zr",
        "Nb",
        "Mo",
        "Tc",
        "Ru",
        "Rh",
        "Pd",
        "Ag",
        "Hf",
        "Ta",
        "W",
        "Re",
        "Os",
        "Ir",
        "Pt",
        "Au",
        "La",
        "Ce",
        "Pr",
        "Nd",
        "Pm",
        "Sm",
        "Eu",
        "Gd",
        "Tb",
        "Dy",
        "Ho",
        "Er",
        "Tm",
        "Yb",
        "Lu",
        "U",
        "Np",
        "Pu",
    ]
)
_ALKALI = frozenset(
    ["Li", "Na", "K", "Rb", "Cs", "Ca", "Sr", "Ba"]
)  # fullerides: C60 anions (spins, metals)


@dataclass(frozen=True)
class Cage:
    center: tuple[float, float, float]  # Cartesian, angstrom
    sphere_atoms: int  # carbon sites on the cage sphere (> 60: split / disordered sites)
    exohedral: tuple[str, ...]  # elements bonded to the cage from outside
    endohedral: tuple[str, ...]  # atoms inside the cage

    @property
    def pristine(self) -> bool:
        return not self.exohedral and not self.endohedral

    @property
    def disordered(self) -> bool:
        return self.sphere_atoms > 60


@dataclass(frozen=True)
class SpinNeighbourhood:
    radius: float  # angstrom
    counts: dict[str, float]  # isotope label -> expected number within radius
    nearest: dict[str, float]  # element -> nearest distance (angstrom) to a cage centre
    gamma2_r6: float  # sum of abundance * gamma^2 / r^6 [ (MHz/T)^2 / angstrom^6 ]


@dataclass(frozen=True)
class HostDescriptor:
    provider: str
    entry_id: str
    formula: str
    cages: tuple[Cage, ...]
    coformer: dict[str, int]  # element -> atoms per cell outside the cages
    cage_spacing: float | None  # nearest centre-centre distance (angstrom)
    spins: SpinNeighbourhood | None
    spin_metals: tuple[str, ...]
    alkali: tuple[str, ...]
    unknown_isotopes: tuple[str, ...]  # elements without isotope data
    meta: dict[str, Any] = field(default_factory=dict)

    @property
    def pristine(self) -> bool:
        return bool(self.cages) and all(c.pristine for c in self.cages)

    @property
    def verdict(self) -> str:
        if not self.cages:
            return "no C60 cage"
        if not self.pristine:
            kinds = {e for c in self.cages for e in c.exohedral}
            if any(c.endohedral for c in self.cages):
                return "endohedral cage"
            return "derivatised cage (" + ", ".join(sorted(kinds)) + ")"
        if self.alkali:
            return "fulleride (" + ", ".join(self.alkali) + "): C60 anions carry spin"
        if self.spin_metals:
            return "metal present (" + ", ".join(self.spin_metals) + "): spin state not determined"
        return "pristine C60 host"

    @property
    def screened(self) -> bool:
        """A pristine host with no element that can carry an electron spin."""
        return self.verdict == "pristine C60 host"


# ---------------------------------------------------------------- geometry
def _frac(cell: FloatArray, cart: FloatArray) -> FloatArray:
    return np.asarray(np.linalg.solve(cell.T, cart.T).T, dtype=float)


_SHIFTS = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])


def _min_image(cell: FloatArray, d: FloatArray) -> FloatArray:
    """Shortest periodic images of displacement vectors (rows). Rounding the fractional
    coordinates alone fails in strongly skewed cells (e.g. the 60-degree primitive cell
    of fcc C60), so the 27 neighbouring images of the rounded vector are compared."""
    d = np.atleast_2d(d)
    f = _frac(cell, d)
    f = f - np.round(f)
    images = (f[:, None, :] + _SHIFTS[None, :, :]) @ cell  # (n, 27, 3)
    best = np.argmin(np.einsum("nij,nij->ni", images, images), axis=1)
    return np.asarray(images[np.arange(len(d)), best], dtype=float)


def _components(n: int, pairs: Sequence[tuple[int, int]]) -> list[list[int]]:
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def _bonded_pairs(cell: FloatArray, pos: FloatArray, cutoff: float) -> list[tuple[int, int]]:
    """Pairs (i < j) closer than ``cutoff`` in any periodic image (k-d tree over the atoms and
    their 26 neighbouring images; exact for cutoffs shorter than the cell widths)."""
    from scipy.spatial import cKDTree

    n = len(pos)
    wrapped = (_frac(cell, pos) % 1.0) @ cell
    images = (_SHIFTS @ cell)[:, None, :] + wrapped[None, :, :]  # (27, n, 3)
    tree = cKDTree(images.reshape(-1, 3))
    pairs: set[tuple[int, int]] = set()
    for i, hits in enumerate(tree.query_ball_point(wrapped, cutoff)):
        for h in hits:
            j = h % n
            if j != i:
                pairs.add((min(i, j), max(i, j)))
    return sorted(pairs)


def _unwrap(cell: FloatArray, pos: FloatArray, members: list[int], cutoff: float) -> FloatArray:
    """Positions of a bonded cluster made contiguous across cell boundaries."""
    sub = pos[members]
    out = np.full_like(sub, np.nan)
    out[0] = sub[0]
    stack, seen = [0], {0}
    while stack:
        i = stack.pop()
        steps = _min_image(cell, sub - sub[i])
        for j in np.nonzero(np.linalg.norm(steps, axis=1) < cutoff)[0]:
            if int(j) not in seen:
                seen.add(int(j))
                out[j] = out[i] + steps[j]
                stack.append(int(j))
    return out


def _cage_center(points: FloatArray) -> FloatArray:
    """Centre of a cage cluster, robust to substituents: the centroid of the atoms near the
    cage sphere, iterated from the centroid of the whole cluster."""
    center = points.mean(axis=0)
    for _ in range(8):
        near = np.abs(np.linalg.norm(points - center, axis=1) - CAGE_RADIUS) <= 0.8
        if near.sum() < 30:
            break
        new = points[near].mean(axis=0)
        if np.linalg.norm(new - center) < 1e-4:
            break
        center = new
    return np.asarray(center, dtype=float)


def find_cages(
    cell: Sequence[Sequence[float]], symbols: Sequence[str], positions: Sequence[Sequence[float]]
) -> list[Cage]:
    """C60 cages in a periodic structure (see the module docstring)."""
    lattice = np.asarray(cell, dtype=float)
    pos = np.asarray(positions, dtype=float)
    sym = np.asarray(symbols)
    carbon = np.nonzero(sym == "C")[0]
    if len(carbon) < 60:
        return []
    cpos = pos[carbon]
    cages: list[Cage] = []
    for members in _components(len(cpos), _bonded_pairs(lattice, cpos, BOND_CC)):
        if len(members) < 60:
            continue
        unwrapped = _unwrap(lattice, cpos, members, BOND_CC)
        center = _cage_center(unwrapped)
        radii = np.linalg.norm(unwrapped - center, axis=1)
        on_sphere = np.abs(radii - CAGE_RADIUS) <= RADIUS_TOLERANCE
        n_sphere = int(on_sphere.sum())
        between = (radii > CAGE_RADIUS + RADIUS_TOLERANCE) & (radii < CAGE_RADIUS + 1.0)
        inside = radii < CAGE_RADIUS - RADIUS_TOLERANCE
        if n_sphere < 60 or between.sum() > 6 or inside.sum() > 6:
            continue  # not a C60: a larger or fused cage, or another carbon framework
        exo: set[str] = set()
        if (radii >= CAGE_RADIUS + 1.0).any():
            exo.add("C")  # carbon substituents bonded to the cage
        others = np.nonzero(sym != "C")[0]
        cage_atoms = unwrapped[on_sphere]
        endo: list[str] = []
        if len(others):
            to_center = np.linalg.norm(_min_image(lattice, pos[others] - center), axis=1)
            endo = [
                str(sym[k]) for k, r in zip(others, to_center, strict=True) if r < ENDOHEDRAL_RADIUS
            ]
            near = others[to_center < CAGE_RADIUS + _EXO_DEFAULT]
            for k in near:
                d = float(np.min(np.linalg.norm(_min_image(lattice, cage_atoms - pos[k]), axis=1)))
                if d < _EXO_CUTOFF.get(str(sym[k]), _EXO_DEFAULT):
                    exo.add(str(sym[k]))
        wrapped = _frac(lattice, center[None, :])[0] % 1.0 @ lattice
        cages.append(
            Cage(
                center=(float(wrapped[0]), float(wrapped[1]), float(wrapped[2])),
                sphere_atoms=n_sphere,
                exohedral=tuple(sorted(exo)),
                endohedral=tuple(sorted(endo)),
            )
        )
    return cages


def nearest_cage_spacing(
    cell: Sequence[Sequence[float]], centers: Sequence[Sequence[float]]
) -> float | None:
    """Nearest centre-centre distance between cages, periodic images included."""
    if not centers:
        return None
    lattice = np.asarray(cell, dtype=float)
    c = np.asarray(centers, dtype=float)
    shifts = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    images = shifts @ lattice
    best = math.inf
    for a in range(len(c)):
        for b in range(len(c)):
            d = np.linalg.norm(c[b] + images - c[a], axis=1)
            if a == b:
                d = d[d > 1e-6]
            best = min(best, float(d.min()))
    return best


def spin_neighbourhood(
    cell: Sequence[Sequence[float]],
    symbols: Sequence[str],
    positions: Sequence[Sequence[float]],
    center: Sequence[float],
    radius: float = 12.0,
) -> tuple[SpinNeighbourhood, tuple[str, ...]]:
    """Spin-bearing nuclei around a cage centre (natural abundance; cage carbons included)."""
    lattice = np.asarray(cell, dtype=float)
    pos = np.asarray(positions, dtype=float)
    reps = max(1, math.ceil(radius / min(np.linalg.norm(lattice, axis=1))) + 1)
    shifts = np.array(
        [
            (i, j, k)
            for i in range(-reps, reps + 1)
            for j in range(-reps, reps + 1)
            for k in range(-reps, reps + 1)
        ]
    )
    images = shifts @ lattice
    counts: dict[str, float] = {}
    nearest: dict[str, float] = {}
    total = 0.0
    unknown: set[str] = set()
    c = np.asarray(center, dtype=float)
    for element in sorted(set(symbols)):
        try:
            abundances = natural_abundances(element)
        except UnknownIsotopeError:
            unknown.add(element)
            continue
        spins = [
            (ISOTOPES[(element, a)], f)
            for a, f in abundances.items()
            if ISOTOPES[(element, a)].has_nuclear_spin
        ]
        if not spins:
            continue
        idx = [i for i, s in enumerate(symbols) if s == element]
        d = np.linalg.norm(pos[idx][:, None, :] + images[None, :, :] - c, axis=2).ravel()
        d = d[(d > 0.5) & (d <= radius)]  # the nitrogen itself sits at the centre
        if not len(d):
            continue
        nearest[element] = float(d.min())
        for iso, frac in spins:
            counts[iso.label] = counts.get(iso.label, 0.0) + frac * len(d)
            gamma = iso.gamma_hz_per_t / 1e6
            total += float(frac * gamma**2 * np.sum(d**-6.0))
    return SpinNeighbourhood(radius, counts, nearest, total), tuple(sorted(unknown))


def describe_host(
    provider: str,
    entry_id: str,
    formula: str,
    cell: Sequence[Sequence[float]],
    symbols: Sequence[str],
    positions: Sequence[Sequence[float]],
    meta: dict[str, Any] | None = None,
) -> HostDescriptor:
    """Cages and structure-derived descriptors of one database structure."""
    cages = find_cages(cell, symbols, positions)
    elements = set(symbols)
    spins: SpinNeighbourhood | None = None
    unknown: tuple[str, ...] = ()
    if cages:
        spins, unknown = spin_neighbourhood(cell, symbols, positions, cages[0].center)
    in_cages = 0
    for cage in cages:
        in_cages += cage.sphere_atoms
    coformer = {e: sum(1 for s in symbols if s == e) for e in sorted(elements)}
    coformer["C"] = coformer.get("C", 0) - in_cages
    coformer = {e: n for e, n in coformer.items() if n > 0}
    return HostDescriptor(
        provider=provider,
        entry_id=entry_id,
        formula=formula,
        cages=tuple(cages),
        coformer=coformer,
        cage_spacing=nearest_cage_spacing(cell, [c.center for c in cages]),
        spins=spins,
        spin_metals=tuple(sorted(elements & _SPIN_METALS)),
        alkali=tuple(sorted(elements & _ALKALI)),
        unknown_isotopes=unknown,
        meta=dict(meta or {}),
    )
