"""Policy/value network and reward model of the layout agent.

Encoder (as in Mirhoseini et al., arXiv:2004.10746, Eq. 5): an Edge-GNN over the
netlist. Each layer computes edge embeddings
e_ij = fc_e(concat(fc_v(v_i), fc_v(v_j), w_ij)) and node embeddings
v_i = mean_j e_ij (residual + layer norm here); the graph embedding is the mean
of the edge embeddings. A metadata MLP embeds the netlist's physics.

Policy: the paper decodes the state embedding with deconvolutions into a 128 x 128
probability map. Here the decoder is a fully convolutional network over physics
feature maps of the canvas (gate-speed and crosstalk maps, occupancy, mask),
conditioned on [graph embedding, current-cell embedding, metadata] by FiLM: a
full-resolution stem, a residual trunk of dilated convolutions at half
resolution (large receptive field at a quarter of the cost), and a
full-resolution fusion with the stem before the logits. It gives cell-level
spatial precision and works for any canvas size (a documented adaptation).
Invalid cells are masked. Value: MLP on the context and pooled trunk features.

Reward model (supervised pre-training, as in the paper): the same encoder plus a
regression head predicting the proxy cost terms of complete placements; its
encoder weights initialise the policy's.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import torch
from torch import nn

from alphaqchip.layout.config import ModelConfig
from alphaqchip.layout.env import EDGE_FEATURES, META_FEATURES, N_MAPS, NODE_FEATURES, Observation

Tensor = torch.Tensor
MASKED = -1e9


@dataclass(frozen=True)
class Dims:
    maps: int = N_MAPS
    node: int = NODE_FEATURES
    edge: int = EDGE_FEATURES
    meta: int = META_FEATURES

    def to_dict(self) -> dict[str, int]:
        return asdict(self)


class EdgeGNN(nn.Module):
    def __init__(self, node_in: int, edge_in: int, hidden: int, layers: int) -> None:
        super().__init__()
        self.inp = nn.Linear(node_in, hidden)
        self.fc_v = nn.ModuleList(nn.Linear(hidden, hidden) for _ in range(layers))
        self.fc_e = nn.ModuleList(nn.Linear(2 * hidden + edge_in, hidden) for _ in range(layers))
        self.norms = nn.ModuleList(nn.LayerNorm(hidden) for _ in range(layers))

    def forward(
        self, nodes: Tensor, edges: Tensor, src: Tensor, dst: Tensor, agg: Tensor
    ) -> tuple[Tensor, Tensor]:
        """nodes (B, N, F), edges (B, 2E, F_e) -> node (B, N, H) and graph (B, H) embeddings."""
        h = torch.relu(self.inp(nodes))
        e = h.new_zeros(h.shape[0], src.shape[0], h.shape[-1])
        for fc_v, fc_e, norm in zip(self.fc_v, self.fc_e, self.norms, strict=True):
            hv = fc_v(h)
            e = torch.relu(fc_e(torch.cat([hv[:, src], hv[:, dst], edges], dim=-1)))
            h = norm(h + torch.matmul(agg, e))
        return h, e.mean(dim=1)


def _meta_mlp(meta_in: int, hidden: int) -> nn.Sequential:
    return nn.Sequential(
        nn.Linear(meta_in, hidden), nn.ReLU(), nn.Linear(hidden, hidden), nn.ReLU()
    )


class PlacementPolicy(nn.Module):
    def __init__(self, spec: ModelConfig | None = None, dims: Dims | None = None) -> None:
        super().__init__()
        self.spec = spec or ModelConfig()
        self.dims = dims or Dims()
        H, C, L = self.spec.hidden, self.spec.conv_channels, len(self.spec.dilations)
        self.gnn = EdgeGNN(self.dims.node, self.dims.edge, H, self.spec.gnn_layers)
        self.meta = _meta_mlp(self.dims.meta, H)
        context = 3 * H
        stem = max(C // 2, 4)
        self.conv_in = nn.Conv2d(self.dims.maps, stem, 3, padding=1)
        self.down = nn.Conv2d(stem, C, 3, stride=2, padding=1)
        self.convs = nn.ModuleList(
            nn.Conv2d(C, C, 3, padding=d, dilation=d) for d in self.spec.dilations
        )
        self.film = nn.Linear(context, 2 * C * L)
        nn.init.zeros_(self.film.weight)
        nn.init.zeros_(self.film.bias)
        self.fuse = nn.Conv2d(C + stem, stem, 1)
        self.refine = nn.Conv2d(stem, stem, 3, padding=1)
        self.head = nn.Conv2d(stem, 1, 1)
        nn.init.normal_(self.head.weight, std=0.01)
        assert self.head.bias is not None
        nn.init.zeros_(self.head.bias)
        # linear skip from the feature maps to the logits (initialised with the optional
        # prior on the weakest partner coupling, map 3)
        self.skip = nn.Conv2d(self.dims.maps, 1, 1, bias=False)
        nn.init.zeros_(self.skip.weight)
        with torch.no_grad():
            self.skip.weight[0, 3] = self.spec.coupling_prior
        self.value = nn.Sequential(nn.Linear(context + 2 * C, 64), nn.ReLU(), nn.Linear(64, 1))

    def context(self, obs: Observation) -> Tensor:
        h, graph = self.gnn(obs.nodes, obs.edges, obs.src, obs.dst, obs.agg)
        B = h.shape[0]
        meta = self.meta(obs.meta).expand(B, -1)
        current = h[torch.arange(B, device=h.device), obs.current]
        return torch.cat([graph, current, meta], dim=-1)

    def forward(self, obs: Observation) -> tuple[Tensor, Tensor]:
        """Masked logits (B, G * G) and state values (B,)."""
        ctx = self.context(obs)
        B, C = ctx.shape[0], self.spec.conv_channels
        film = self.film(ctx).view(B, len(self.convs), 2, C, 1, 1)
        x0 = torch.relu(self.conv_in(obs.maps))
        x = torch.relu(self.down(x0))
        for k, conv in enumerate(self.convs):
            y = x * (1.0 + film[:, k, 0]) + film[:, k, 1]
            x = x + conv(torch.relu(y))
        up = nn.functional.interpolate(x, size=x0.shape[-2:], mode="nearest")
        y = torch.relu(self.fuse(torch.cat([up, x0], dim=1)))
        y = torch.relu(y + self.refine(y))
        logits = (self.head(y) + self.skip(obs.maps)).flatten(1)
        logits = logits.masked_fill(~obs.mask, MASKED)
        pooled = torch.cat([x.mean(dim=(2, 3)), x.amax(dim=(2, 3))], dim=-1)
        value = self.value(torch.cat([ctx, pooled], dim=-1)).squeeze(-1)
        return logits, value

    def config(self) -> dict[str, object]:
        return {"model": self.spec.model_dump(), "dims": self.dims.to_dict()}


class RewardModel(nn.Module):
    """Encoder of :class:`PlacementPolicy` with a regression head on complete placements."""

    def __init__(
        self, n_targets: int, spec: ModelConfig | None = None, dims: Dims | None = None
    ) -> None:
        super().__init__()
        self.spec = spec or ModelConfig()
        self.dims = dims or Dims()
        H = self.spec.hidden
        self.gnn = EdgeGNN(self.dims.node, self.dims.edge, H, self.spec.gnn_layers)
        self.meta = _meta_mlp(self.dims.meta, H)
        self.head = nn.Sequential(
            nn.Linear(3 * H, 64), nn.ReLU(), nn.Linear(64, 64), nn.ReLU(), nn.Linear(64, n_targets)
        )

    def forward(
        self, nodes: Tensor, edges: Tensor, meta: Tensor, src: Tensor, dst: Tensor, agg: Tensor
    ) -> Tensor:
        h, graph = self.gnn(nodes, edges, src, dst, agg)
        m = self.meta(meta)
        if m.dim() == 1:
            m = m.expand(h.shape[0], -1)
        return self.head(torch.cat([graph, h.mean(dim=1), m], dim=-1))

    def encoder_state(self) -> dict[str, dict[str, Tensor]]:
        return {"gnn": self.gnn.state_dict(), "meta": self.meta.state_dict()}


def load_encoder(policy: PlacementPolicy, state: dict[str, dict[str, Tensor]]) -> None:
    """Initialise the policy's Edge-GNN and metadata MLP from a pre-trained reward model."""
    policy.gnn.load_state_dict(state["gnn"])
    policy.meta.load_state_dict(state["meta"])
