"""Framework-agnostic graph featurisation (numpy arrays a GNN can consume).

Missing numeric values are encoded as 0 with an explicit availability mask
column, so a learned model can distinguish "unknown" from "zero".
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import networkx as nx
import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import ComponentRole, CouplingMechanism, DegreeOfFreedom

FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int64]

ROLES = [r.value for r in ComponentRole]
DOFS = [d.value for d in DegreeOfFreedom]
MECHANISMS = [m.value for m in CouplingMechanism]


@dataclass(frozen=True)
class GraphArrays:
    node_ids: list[str]
    x: FloatArray  # (n_nodes, n_node_features)
    edge_index: IntArray  # (2, n_edges), both directions
    edge_attr: FloatArray  # (n_edges, n_edge_features)
    node_feature_names: list[str]
    edge_feature_names: list[str]


def _one_hot(value: str, vocab: list[str]) -> list[float]:
    return [1.0 if value == v else 0.0 for v in vocab]


def _log_or_missing(value: float | None) -> tuple[float, float]:
    if value is None or value <= 0 or not math.isfinite(value):
        return 0.0, 0.0
    return math.log10(value), 1.0


def node_feature_names() -> list[str]:
    return (
        [f"role={r}" for r in ROLES]
        + [f"dof={d}" for d in DOFS]
        + ["spin", "fixed_stage", "is_data", "log10_T1", "has_T1", "log10_T2", "has_T2"]
    )


def edge_feature_names() -> list[str]:
    return [f"mech={m}" for m in MECHANISMS] + [
        "intercell",
        "log10_strength",
        "has_strength",
        "log10_distance",
        "has_distance",
    ]


def graph_to_arrays(g: nx.MultiGraph) -> GraphArrays:
    node_ids = list(g.nodes)
    index = {n: i for i, n in enumerate(node_ids)}
    rows = []
    for n in node_ids:
        a = g.nodes[n]
        t1, has_t1 = _log_or_missing(a.get("T1_s"))
        t2, has_t2 = _log_or_missing(a.get("T2_hahn_s"))
        rows.append(
            _one_hot(a["role"], ROLES)
            + _one_hot(a["dof"], DOFS)
            + [
                float(a.get("spin", 0.0)),
                float(a.get("fixed_stage", False)),
                float(a.get("is_data", False)),
                t1,
                has_t1,
                t2,
                has_t2,
            ]
        )
    edges, attrs = [], []
    for u, v, data in g.edges(data=True):
        strength, has_s = _log_or_missing(
            abs(data["strength_hz"]) if data.get("strength_hz") else None
        )
        dist, has_d = _log_or_missing(data.get("distance_m"))
        feat = [
            *_one_hot(data["mechanism"], MECHANISMS),
            float(data.get("intercell", False)),
            strength,
            has_s,
            dist,
            has_d,
        ]
        for a_, b_ in ((u, v), (v, u)):
            edges.append((index[a_], index[b_]))
            attrs.append(feat)
    edge_index = np.array(edges, dtype=np.int64).T if edges else np.zeros((2, 0), dtype=np.int64)
    edge_attr = np.array(attrs, dtype=float) if attrs else np.zeros((0, len(edge_feature_names())))
    return GraphArrays(
        node_ids,
        np.array(rows, dtype=float),
        edge_index,
        edge_attr,
        node_feature_names(),
        edge_feature_names(),
    )
