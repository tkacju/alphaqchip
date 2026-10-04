"""Configurations of N + C60 to be labelled by DFT (roadmap: NequIP step 2).

The set covers what an implantation potential is asked to describe:

* **approach paths** - for each surface site type (hexagon centre, pentagon
  centre, 6:6 bond, 5:6 bond, atom top) the N atom moves along the site
  direction from the cage centre through the cage wall to 6 Angstrom outside,
  densest around the wall crossing (the barrier region of implantation);
* **rattled copies** of every path frame (Gaussian displacements of all atoms),
  because the cage deforms while N passes;
* **endohedral** frames: N displaced up to 1 Angstrom from the centre;
* **exohedral** frames: N 1.5-6 Angstrom outside the surface in random
  directions;
* **references**: an isolated N atom and the empty cage (binding energies,
  per-species energy shifts).

Frames with an N-C distance below ``min_nc_distance`` (default 0.8 Angstrom)
are dropped: plane-wave pseudopotential cores overlap there, so DFT labels are
unreliable and the ZBL term must take over (see docs/roadmap.md, step 7). Every
frame sits in a periodic vacuum box. The frames are unlabelled; the manifest
says so.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import networkx as nx
import numpy as np
import numpy.typing as npt

from alphaqchip.atomistics.c60 import bond_lengths, c60_positions
from alphaqchip.atomistics.datasets import DatasetManifest, LabelSource
from alphaqchip.core.provenance import Provenance

FloatArray = npt.NDArray[np.float64]
SITE_TYPES = ("hexagon", "pentagon", "bond_66", "bond_56", "atom")
#: Offsets (Angstrom) from the wall crossing along each approach path; the cage centre is added.
DEFAULT_OFFSETS = (
    -3.0, -2.0, -1.5, -1.0, -0.7, -0.5, -0.3, -0.15, 0.0, 0.15, 0.3, 0.5, 0.7,
    1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0,
)  # fmt: skip


@dataclass(frozen=True)
class Site:
    kind: str
    direction: FloatArray  # unit vector from the cage centre
    wall_radius: float  # distance of the site point (ring centroid, bond midpoint, atom)


def cage_sites(positions: FloatArray, bond_cutoff: float = 1.6) -> dict[str, Site]:
    """One representative site of each type (all sites of a type are equivalent in Ih C60)."""
    pos = np.asarray(positions, dtype=float)
    pos = pos - pos.mean(axis=0)
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    graph = nx.Graph(
        [(i, j) for i in range(len(pos)) for j in range(i + 1, len(pos)) if d[i, j] < bond_cutoff]
    )
    rings = sorted((sorted(c) for c in nx.simple_cycles(graph, length_bound=6)), key=tuple)
    pentagons = [r for r in rings if len(r) == 5]
    hexagons = [r for r in rings if len(r) == 6]
    if len(pentagons) != 12 or len(hexagons) != 20:
        raise ValueError(f"not a C60 cage: {len(pentagons)} pentagons, {len(hexagons)} hexagons")
    in_pentagon = {frozenset((a, b)) for p in pentagons for a in p for b in p}
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    bond_56 = next(e for e in edges if frozenset(e) in in_pentagon)
    bond_66 = next(e for e in edges if frozenset(e) not in in_pentagon)

    def site(kind: str, atoms: list[int] | tuple[int, ...]) -> Site:
        point = pos[list(atoms)].mean(axis=0)
        radius = float(np.linalg.norm(point))
        return Site(kind, point / radius, radius)

    return {
        "hexagon": site("hexagon", hexagons[0]),
        "pentagon": site("pentagon", pentagons[0]),
        "bond_66": site("bond_66", bond_66),
        "bond_56": site("bond_56", bond_56),
        "atom": site("atom", (0,)),
    }


def _frame(
    cage: FloatArray, n_position: FloatArray | None, box: float, info: dict[str, Any]
) -> Any:
    from ase import Atoms

    if n_position is None:
        atoms = Atoms("C60", positions=cage)
    else:
        atoms = Atoms("C60N", positions=np.vstack([cage, n_position]))
    atoms.set_cell([box] * 3)
    atoms.positions += box / 2.0
    atoms.pbc = True
    if n_position is not None:
        info = {**info, "min_nc_distance": float(np.min(np.linalg.norm(cage - n_position, axis=1)))}
    atoms.info.update(info)
    return atoms


def generate_configurations(
    cage: FloatArray | None = None,
    *,
    offsets: tuple[float, ...] = DEFAULT_OFFSETS,
    rattled_copies: int = 1,
    rattle_angstrom: float = 0.05,
    n_endohedral: int = 40,
    n_exohedral: int = 30,
    min_nc_distance: float = 0.8,
    box_angstrom: float = 20.0,
    seed: int = 0,
) -> list[Any]:
    """Unlabelled ASE ``Atoms`` frames (see module docstring); ``cage`` defaults to
    :func:`~alphaqchip.atomistics.c60.c60_positions` (gas-phase bond lengths)."""
    rng = np.random.default_rng(seed)
    base = np.asarray(c60_positions() if cage is None else cage, dtype=float)
    base = base - base.mean(axis=0)
    radius = float(np.linalg.norm(base, axis=1).mean())
    frames: list[Any] = []

    def rattled(scale: float) -> FloatArray:
        return base + rng.normal(scale=scale, size=base.shape)

    for kind, site in cage_sites(base).items():
        radii = sorted({0.0, *(site.wall_radius + o for o in offsets if site.wall_radius + o > 0)})
        for r in radii:
            n_pos = site.direction * r
            if np.min(np.linalg.norm(base - n_pos, axis=1)) < min_nc_distance:
                continue
            info = {"config_type": "approach", "site": kind, "r_from_centre": r,
                    "offset_from_wall": r - site.wall_radius}  # fmt: skip
            frames.append(_frame(base, n_pos, box_angstrom, {**info, "rattle": 0.0}))
            for _ in range(rattled_copies):
                cage_r = rattled(rattle_angstrom)
                n_r = n_pos + rng.normal(scale=rattle_angstrom, size=3)
                if np.min(np.linalg.norm(cage_r - n_r, axis=1)) >= min_nc_distance:
                    frames.append(
                        _frame(cage_r, n_r, box_angstrom, {**info, "rattle": rattle_angstrom})
                    )
    for _ in range(n_endohedral):
        direction = rng.normal(size=3)
        n_pos = direction / np.linalg.norm(direction) * rng.uniform(0.0, 1.0)
        info = {"config_type": "endohedral", "rattle": rattle_angstrom}
        frames.append(_frame(rattled(rattle_angstrom), n_pos, box_angstrom, info))
    for _ in range(n_exohedral):
        direction = rng.normal(size=3)
        n_pos = direction / np.linalg.norm(direction) * (radius + rng.uniform(1.5, 6.0))
        info = {"config_type": "exohedral", "rattle": rattle_angstrom}
        frames.append(_frame(rattled(rattle_angstrom), n_pos, box_angstrom, info))
    from ase import Atoms

    isolated_n = Atoms("N", positions=[[0.0, 0.0, 0.0]], cell=[box_angstrom] * 3, pbc=True)
    isolated_n.positions += box_angstrom / 2.0
    isolated_n.info.update({"config_type": "reference", "species": "N"})
    frames += [_frame(base, None, box_angstrom, {"config_type": "reference", "species": "C60"}),
               isolated_n]  # fmt: skip
    return frames


def summarize(frames: list[Any]) -> dict[str, Any]:
    counts: dict[str, int] = {}
    for atoms in frames:
        key = atoms.info.get("config_type", "?")
        if key == "approach":
            key = f"approach:{atoms.info['site']}"
        counts[key] = counts.get(key, 0) + 1
    min_nc = [a.info["min_nc_distance"] for a in frames if "min_nc_distance" in a.info]
    return {"frames": len(frames), "by_type": counts, "min_nc_distance": min(min_nc)}


def write_configuration_set(
    directory: str | Path, *, cage_source: str = "Hedberg 1991 gas-phase geometry", **kwargs: Any
) -> dict[str, Any]:
    """Write ``configurations.extxyz`` (unlabelled) and ``manifest.json``; returns a summary."""
    from ase.io import write

    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    frames = generate_configurations(**kwargs)
    write(root / "configurations.extxyz", frames, format="extxyz")
    cage_bonds = bond_lengths(frames[-2].positions)  # the reference cage
    summary = {
        **summarize(frames),
        "cage": cage_source,
        "cage_bond_lengths": [float(np.min(cage_bonds)), float(np.max(cage_bonds))],
    }
    manifest = DatasetManifest(
        name="nc60_configurations",
        files=["configurations.extxyz"],
        labels=LabelSource(method="unknown", notes="unlabelled; to be labelled by DFT"),
        intended_use="N + C60 implantation potential (NequIP), after DFT labelling",
        provenance=Provenance.design("configuration set generated by alphaqchip (geometry only)"),
    )
    (root / "manifest.json").write_text(json.dumps(manifest.model_dump(mode="json"), indent=2))
    (root / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary
