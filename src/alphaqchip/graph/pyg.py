"""Optional PyTorch Geometric export (``pip install -e ".[gnn]"``); not in the base install."""

from __future__ import annotations

from typing import Any

import networkx as nx

from alphaqchip.graph.features import graph_to_arrays


def to_pyg(g: nx.MultiGraph) -> Any:
    """Convert a candidate graph into ``torch_geometric.data.Data``."""
    try:
        import torch
        from torch_geometric.data import Data
    except ImportError as exc:
        raise ImportError('PyTorch Geometric is optional: pip install -e ".[gnn]"') from exc
    arrays = graph_to_arrays(g)
    return Data(
        x=torch.tensor(arrays.x, dtype=torch.float32),
        edge_index=torch.tensor(arrays.edge_index, dtype=torch.long),
        edge_attr=torch.tensor(arrays.edge_attr, dtype=torch.float32),
        node_ids=arrays.node_ids,
    )
