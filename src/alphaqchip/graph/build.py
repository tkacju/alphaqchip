"""Candidate -> networkx graphs.

* :func:`cell_graph`: one unit cell; intercell couplings appear as edges with
  ``intercell=True`` (self-loops when a component couples to its own copy).
* :func:`tile`: a patch of cells on a square or linear lattice, with intercell
  couplings resolved to concrete neighbour pairs (the chip-level graph a
  placement / topology agent would act on).

Node attributes: role, dof, label, material kind, spin, thermal stage flag,
nominal coherence times. Edge attributes: mechanism, nominal strength (Hz),
nominal distance (m), intercell flag, coupling id.
"""

from __future__ import annotations

from typing import Any

import networkx as nx

from alphaqchip.core.models import Candidate, Component, Coupling


def _node_attrs(candidate: Candidate, comp: Component) -> dict[str, Any]:
    coh = comp.coherence
    material = candidate.materials[comp.material]
    return {
        "component": comp.id,
        "role": comp.role.value,
        "dof": comp.dof.value,
        "label": comp.label,
        "material_kind": material.kind,
        "spin": comp.spin.spin if comp.spin is not None else 0.0,
        "fixed_stage": comp.thermal_stage is not None,
        "stage_K": comp.thermal_stage.magnitude("K") if comp.thermal_stage is not None else None,
        "T1_s": coh.T1.magnitude("s") if coh is not None and coh.T1 is not None else None,
        "T2_hahn_s": coh.T2_hahn.magnitude("s")
        if coh is not None and coh.T2_hahn is not None
        else None,
        "is_data": comp.id == candidate.cell.data_component,
    }


def _edge_attrs(coup: Coupling) -> dict[str, Any]:
    return {
        "coupling": coup.id,
        "mechanism": coup.mechanism.value,
        "strength_hz": coup.strength.magnitude("Hz") if coup.strength is not None else None,
        "distance_m": coup.distance.magnitude("m") if coup.distance is not None else None,
        "intercell": coup.intercell,
    }


def cell_graph(candidate: Candidate) -> nx.MultiGraph:
    g = nx.MultiGraph(candidate_id=candidate.id, family=candidate.family.value, name=candidate.name)
    for comp in candidate.components:
        g.add_node(comp.id, **_node_attrs(candidate, comp))
    for coup in candidate.couplings:
        g.add_edge(coup.source, coup.target, key=coup.id, **_edge_attrs(coup))
    return g


def tile(candidate: Candidate, nx_cells: int, ny_cells: int = 1) -> nx.MultiGraph:
    """Patch of ``nx_cells x ny_cells`` unit cells (nearest-neighbour intercell links)."""
    if nx_cells < 1 or ny_cells < 1:
        raise ValueError("patch size must be positive")
    g = nx.MultiGraph(
        candidate_id=candidate.id,
        family=candidate.family.value,
        name=candidate.name,
        shape=(nx_cells, ny_cells),
    )

    def node(cx: int, cy: int, comp_id: str) -> str:
        return f"({cx},{cy}):{comp_id}"

    for cx in range(nx_cells):
        for cy in range(ny_cells):
            for comp in candidate.components:
                g.add_node(node(cx, cy, comp.id), cell=(cx, cy), **_node_attrs(candidate, comp))
            for coup in candidate.couplings:
                if not coup.intercell:
                    g.add_edge(
                        node(cx, cy, coup.source),
                        node(cx, cy, coup.target),
                        key=f"{coup.id}@{cx},{cy}",
                        **_edge_attrs(coup),
                    )
    neighbours = [(1, 0), (0, 1)]
    for cx in range(nx_cells):
        for cy in range(ny_cells):
            for dx, dy in neighbours:
                nxc, nyc = cx + dx, cy + dy
                if nxc >= nx_cells or nyc >= ny_cells:
                    continue
                for coup in candidate.couplings:
                    if coup.intercell:
                        g.add_edge(
                            node(cx, cy, coup.source),
                            node(nxc, nyc, coup.target),
                            key=f"{coup.id}@{cx},{cy}->{nxc},{nyc}",
                            **_edge_attrs(coup),
                        )
    return g
