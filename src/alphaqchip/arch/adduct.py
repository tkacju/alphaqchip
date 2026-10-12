"""A model solid of C60-C9H8O for nuclear-spin-bath (CCE) estimates.

**Not a measured structure.** The adduct's topology is in the preprint's SI, which is not
available, and no crystal structure is known. This model keeps what controls a nuclear-bath
calculation and labels the rest as assumptions.

**The molecule:**
- an Ih C60 cage (gas-phase bond lengths 1.458 / 1.401 A);
- one addend with 9 C, 1 O and 8 H at the stoichiometry C60-C9H8O, standing on a [6,6] bond;
- four aliphatic H close to the cage, at 5.0-5.9 A from its centre, where N sits;
- four aromatic H farther out, at 7.4-8.7 A;
- natural 13C (1.07 %) on all 69 carbons.

**Packing.** fcc, four molecules per cubic cell. The lattice constant is scaled from C60's
14.17 A by the volume ratio (default 15.1 A, varied in the uncertainty runs), with random addend
orientations; orientations that clash are redrawn.

The central N@ molecule sits at the origin with its addend along +z, the field direction.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import numpy.typing as npt

from alphaqchip.spin.cce import Structure

FloatArray = npt.NDArray[np.float64]


def c60_cage(single: float = 1.458, double: float = 1.401) -> FloatArray:
    """Ih C60 (A): atoms at fraction f = 1/(2 + double/single) along each icosahedron edge."""
    phi = (1 + 5**0.5) / 2
    ico = []
    for s1, s2 in itertools.product((-1, 1), (-1, 1)):
        ico += [(0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1)]
    ico_a = np.array(ico, dtype=float)
    edges = [(i, j) for i in range(12) for j in range(i + 1, 12)
             if abs(np.linalg.norm(ico_a[i] - ico_a[j]) - 2.0) < 1e-6]
    f = 1.0 / (2.0 + double / single)
    pts = []
    for i, j in edges:
        pts.append(ico_a[i] + f * (ico_a[j] - ico_a[i]))
        pts.append(ico_a[j] + f * (ico_a[i] - ico_a[j]))
    return np.asarray(np.array(pts) * (single / (2.0 * f)))


#: addend atoms in a local frame (u: outward along the addend axis, v: along the [6,6] bond,
#: w: completes the right-handed frame), angstrom from the cage centre (model, see module doc)
_ADDEND_LOCAL: tuple[tuple[str, tuple[float, float, float]], ...] = (
    ("C", (4.95, 0.78, 0.0)), ("C", (4.95, -0.78, 0.0)),  # bridgeheads on the [6,6] bond
    ("C", (5.65, 0.0, 1.15)),  # bridge (ketone carbon)
    ("O", (6.05, 0.0, 2.25)),
    ("C", (5.85, 0.70, -1.10)), ("C", (5.85, -0.70, -1.10)),  # ring-fusion carbons
    ("C", (6.90, 1.40, -1.65)), ("C", (6.90, -1.40, -1.65)),
    ("C", (7.75, 0.70, -2.15)), ("C", (7.75, -0.70, -2.15)),
    ("H", (5.25, 1.75, 0.55)), ("H", (5.25, -1.75, 0.55)),  # aliphatic H near the cage
    ("H", (5.55, 1.25, -1.90)), ("H", (5.55, -1.25, -1.90)),
    ("H", (7.20, 2.45, -1.45)), ("H", (7.20, -2.45, -1.45)),  # aromatic H
    ("H", (8.55, 1.25, -2.60)), ("H", (8.55, -1.25, -2.60)),
)


def _frame(axis: FloatArray, roll: float) -> FloatArray:
    u = axis / np.linalg.norm(axis)
    trial = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    v = np.cross(u, trial)
    v /= np.linalg.norm(v)
    w = np.cross(u, v)
    c, s = math.cos(roll), math.sin(roll)
    v, w = c * v + s * w, -s * v + c * w
    return np.vstack([u, v, w])  # rows


def molecule(
    center: FloatArray, axis: FloatArray, roll: float, scale: float = 1.0
) -> list[tuple[str, FloatArray]]:
    """Cage + addend of one C60-C9H8O, addend along ``axis``. ``scale`` stretches the addend's
    radial distances (uncertainty runs)."""
    atoms: list[tuple[str, FloatArray]] = [("C", center + p) for p in c60_cage()]
    m = _frame(np.asarray(axis, dtype=float), roll)
    for sym, (u, v, w) in _ADDEND_LOCAL:
        local = np.array([3.5 + (u - 3.5) * scale, v, w])
        atoms.append((sym, center + local @ m))
    return atoms


def model_solid(
    a: float = 15.1, seed: int = 1, scale: float = 1.0, min_contact: float = 1.0,
    protect_radius: float = 4.5, tries: int = 5000,
) -> Structure:
    """fcc cell (4 molecules). The molecule at the origin has its addend along +z; the others
    take random orientations.

    - **Contacts.** Interatomic contacts between molecules, periodic images included, are at
      least ``min_contact`` A. The default 1.0 A is relaxed: random orientations do not pack
      clash-free below a = 18 A, whereas a real solid packs cooperatively.
    - **Protected region.** No atom of another molecule comes within ``protect_radius`` A of
      the central N, so no proton sits inside the cage.

    The lattice constant brackets the unknown density: 15.1 A (relaxed contacts, 9.3 H/nm^3),
    18 A (clash-free, 5.5 H/nm^3)."""
    rng = np.random.default_rng(seed)
    sites = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]) * a
    cell = np.eye(3) * a
    origin = [("N", np.zeros(3))]
    per_site = max(50, tries // 20)
    for _restart in range(200):
        placed: list[tuple[str, FloatArray]] = molecule(
            sites[0], np.array([0.0, 0.0, 1.0]), 0.0, scale)
        ok = True
        for s in sites[1:]:
            for _ in range(per_site):
                axis = rng.normal(size=3)
                cand = molecule(s, axis, float(rng.uniform(0, 2 * math.pi)), scale)
                if (_clear(cand, placed, cell, min_contact)
                        and _clear(cand, cand, cell, min_contact, periodic_only=True)
                        and _clear(cand, origin, cell, protect_radius)):
                    placed += cand
                    break
            else:
                ok = False
                break
        if ok:
            break
    else:
        raise RuntimeError(f"no clash-free orientations at lattice constant {a} A")
    symbols = tuple(sym for sym, _ in placed)
    positions = tuple((float(q[0]), float(q[1]), float(q[2]))
                      for q in (np.mod(p, a) for _, p in placed))
    cell_rows = tuple((float(r[0]), float(r[1]), float(r[2])) for r in cell)
    return Structure(
        cell=cell_rows,
        symbols=symbols,
        positions=positions,
        source={"model": "C60-C9H8O fcc model solid (alphaqchip.arch.adduct)",
                "lattice_A": str(a), "seed": str(seed), "addend_scale": str(scale)},
    )


def _clear(
    a_atoms: list[tuple[str, FloatArray]], b_atoms: list[tuple[str, FloatArray]],
    cell: FloatArray, dmin: float, periodic_only: bool = False,
) -> bool:
    pa = np.array([p for _, p in a_atoms])
    pb = np.array([p for _, p in b_atoms])
    shifts = [np.array(s) @ cell for s in itertools.product((-1, 0, 1), repeat=3)]
    for sh in shifts:
        if periodic_only and not np.any(sh):
            continue
        d = np.linalg.norm(pa[:, None, :] - (pb[None, :, :] + sh), axis=-1)
        if float(np.min(d)) < dmin:
            return False
    return True
