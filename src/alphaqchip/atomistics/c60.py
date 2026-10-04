"""C60 cage geometry: two bond lengths, and molecules extracted from crystal structures.

Real C60 has two bond lengths: 6:6 bonds (shared by two hexagons) and 5:6
bonds (pentagon edges). Gas-phase electron diffraction gives r(6:6) =
1.401(10) Angstrom and r(5:6) = 1.458(6) Angstrom (:data:`BOND_66`,
:data:`BOND_56`).

:func:`c60_positions` builds the cage exactly from the two lengths: on each of
the 30 edges of an icosahedron with edge ``a = b66 + 2 b56`` sit two atoms, a
fraction ``t = b56 / a`` from either end. The five atoms near one icosahedron
vertex form a regular pentagon of side ``t a = b56``, and the two atoms on one
edge are ``(1 - 2t) a = b66`` apart. Equal lengths give the ideal template
(:func:`alphaqchip.atomistics.ase_adapter.ideal_c60_positions`).
"""

from __future__ import annotations

from collections.abc import Sequence
from itertools import combinations

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import FidelityLevel, MeasurementBasis, SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.provenance import Provenance
from alphaqchip.core.uncertainty import NormalUncertainty

FloatArray = npt.NDArray[np.float64]
GOLDEN = (1.0 + np.sqrt(5.0)) / 2.0

HEDBERG_1991 = (
    "K. Hedberg, L. Hedberg, D. S. Bethune, C. A. Brown, H. C. Dorn, R. D. Johnson, "
    "M. de Vries, Science 254, 410 (1991): gas-phase electron diffraction of C60"
)
_GED = Provenance(
    source_type=SourceType.EXPERIMENT,
    fidelity=FidelityLevel.F6_EXPERIMENT,
    measurement_basis=MeasurementBasis.ENSEMBLE,
    reference=HEDBERG_1991,
    notes="r_g distances of free C60 molecules",
)
BOND_66 = Estimate(
    value=1.401, unit="angstrom", uncertainty=NormalUncertainty(std=0.010), provenance=_GED
)
BOND_56 = Estimate(
    value=1.458, unit="angstrom", uncertainty=NormalUncertainty(std=0.006), provenance=_GED
)


def icosahedron_vertices(edge: float) -> FloatArray:
    """12 vertices (cyclic permutations of (0, +-1, +-phi)) scaled to the given edge length."""
    base = []
    for s1 in (-1.0, 1.0):
        for s2 in (-1.0, 1.0):
            base += [(0.0, s1, s2 * GOLDEN), (s1, s2 * GOLDEN, 0.0), (s2 * GOLDEN, 0.0, s1)]
    return np.array(base) * (edge / 2.0)


def c60_positions(bond_66: float = 1.401, bond_56: float = 1.458) -> FloatArray:
    """60 cage positions (Angstrom, centred at the origin) with the two given bond lengths."""
    if bond_66 <= 0 or bond_56 <= 0:
        raise ValueError("bond lengths must be positive")
    edge = bond_66 + 2.0 * bond_56
    t = bond_56 / edge
    ico = icosahedron_vertices(edge)
    out = []
    for i, j in combinations(range(12), 2):
        if abs(np.linalg.norm(ico[i] - ico[j]) - edge) < 1e-9 * edge:
            out.append((1.0 - t) * ico[i] + t * ico[j])
            out.append(t * ico[i] + (1.0 - t) * ico[j])
    coords = np.array(sorted(map(tuple, np.round(out, 12))), dtype=float)
    if coords.shape != (60, 3):
        raise RuntimeError(f"expected 60 positions, got {coords.shape[0]}")
    return coords


def bond_lengths(positions: FloatArray, cutoff: float = 1.6) -> FloatArray:
    """Sorted distances of all atom pairs closer than ``cutoff`` (Angstrom)."""
    pos = np.asarray(positions, dtype=float)
    d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
    i, j = np.triu_indices(len(pos), k=1)
    pairs = d[i, j]
    return np.sort(pairs[pairs < cutoff])


def cage_radius(positions: FloatArray) -> float:
    """Mean distance of the atoms from their centroid (Angstrom)."""
    pos = np.asarray(positions, dtype=float)
    return float(np.linalg.norm(pos - pos.mean(axis=0), axis=1).mean())


def molecules_in_crystal(
    lattice_vectors: Sequence[Sequence[float]],
    positions: FloatArray,
    symbols: Sequence[str],
    *,
    bond_cutoff: float = 1.8,
) -> list[tuple[list[str], FloatArray]]:
    """Molecules of a periodic structure: bonded clusters under the minimum-image convention,
    unwrapped so each molecule is contiguous (positions in Angstrom)."""
    cell = np.asarray(lattice_vectors, dtype=float)
    inverse = np.linalg.inv(cell)
    pos = np.asarray(positions, dtype=float)
    n = len(pos)

    def minimum_image(vector: FloatArray) -> FloatArray:
        frac = vector @ inverse
        return np.asarray((frac - np.round(frac)) @ cell, dtype=float)

    neighbours: list[list[int]] = [[] for _ in range(n)]
    for a in range(n):
        delta = minimum_image(pos - pos[a])
        close = np.where(np.linalg.norm(delta, axis=1) < bond_cutoff)[0]
        neighbours[a] = [int(b) for b in close if b != a]
    seen = np.zeros(n, dtype=bool)
    molecules = []
    for start in range(n):
        if seen[start]:
            continue
        unwrapped = {start: pos[start]}
        stack, seen[start] = [start], True
        while stack:
            a = stack.pop()
            for b in neighbours[a]:
                if not seen[b]:
                    seen[b] = True
                    unwrapped[b] = unwrapped[a] + minimum_image(pos[b] - pos[a])
                    stack.append(b)
        order = sorted(unwrapped)
        molecules.append(([symbols[k] for k in order], np.array([unwrapped[k] for k in order])))
    return molecules
