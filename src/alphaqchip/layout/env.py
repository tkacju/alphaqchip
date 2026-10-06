"""Batched sequential placement of qubit cells on a grid canvas (AlphaChip's MDP).

An episode places the cells of one netlist one at a time, in breadth-first order
over the intended couplings (``LayoutNetlist.order``); the first cell goes to the
canvas centre. ``B`` episodes run in parallel as tensors on one device. Each
action picks a grid cell; the mask (AlphaChip's density/overlap mask) allows
cells at least the minimum spacing away from every placed cell and within
``reach_pitches`` of a placed coupling partner (if that leaves nothing, only the
spacing rule applies). The reward comes at the end from :class:`LayoutProxy`.

The grid resolves the minimum spacing with ``grid_per_spacing`` cells (default 4,
i.e. 1/8 of the pitch at the default minimum spacing of half the pitch): lattices
whose couplings run along the grid axes at a multiple of the cell size lie exactly
on grid points, others are approximated to within half a cell. The canvas is
``canvas_factor`` times the regular patch.

State seen by the policy (all dimensionless):

* feature maps over the canvas (``N_MAPS``): occupancy, data occupancy, mask, the
  weakest coupling to the placed partners of the current cell at each grid cell
  (gate speed), the coupling load from placed non-partners (crosstalk), the
  fraction of placed partners within reach, and x/y coordinates;
* the netlist graph: node features (kind, placed, current, position, partner
  progress, weakest partner coupling, crosstalk load) and edge features (both
  placed, coupling, angle to the field, distance) for the Edge-GNN;
* metadata of the netlist (field direction, coherence times in units of the
  coupling, error rates, code distance, canvas resolution).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import torch

from alphaqchip.layout.config import CanvasConfig
from alphaqchip.layout.netlist import DATA, LayoutNetlist
from alphaqchip.layout.proxy import LayoutProxy, ProxyWeights

Tensor = torch.Tensor

N_MAPS = 8
NODE_FEATURES = 9
EDGE_FEATURES = 4


def _lognorm(x: Tensor, low: float, high: float) -> Tensor:
    """log10(x) mapped linearly from [low, high] to [0, 1] (clipped to [0, 1.5])."""
    return ((torch.log10(x.clamp_min(10.0**low)) - low) / (high - low)).clamp(0.0, 1.5)


def metadata_vector(netlist: LayoutNetlist, grid: int, cell: float, j_norm: float) -> np.ndarray:
    """Per-netlist features (dimensionless; times in units of 1 / J_norm)."""
    p = netlist.physics

    def lg(x: float, scale: float, floor: float = 1e-9) -> float:
        return float(np.log10(max(x, floor)) / scale)

    return np.asarray(
        [
            *p.field_direction,
            lg(p.T1_s * j_norm, 6),
            lg(p.T2_s * j_norm, 6),
            lg(p.T1_data_s * j_norm, 6),
            lg(p.T2_data_s * j_norm, 6),
            lg(p.t_round_other_s * j_norm, 6, 1e-6),
            lg(p.t_2q_other_s * j_norm, 6, 1e-6),
            lg(p.control_error_2q, 6, 1e-6),
            lg(p.gate_crosstalk, 6, 1e-6),
            lg(p.p_2q_other, 6, 1e-6),
            lg(p.p_1q, 6, 1e-6),
            lg(p.p_meas, 6, 1e-6),
            lg(p.p_reset, 6, 1e-6),
            lg(p.crosstalk_suppression, 9),
            p.min_spacing_m / p.reference_pitch_m,
            1.0 if p.coupling_law == "dipolar" else 0.0,
            1.0 if p.crosstalk_channel == "2q" else 0.0,
            lg(p.qec_threshold, 3),
            netlist.distance / 10.0,
            netlist.n_nodes / 100.0,
            grid / 128.0,
            cell,
            p.gate_layers / 4.0,
            *p.weights,
        ],
        dtype=np.float32,
    )


META_FEATURES = 30


@dataclass(frozen=True)
class Observation:
    maps: Tensor  # (B, N_MAPS, G, G)
    nodes: Tensor  # (B, N, NODE_FEATURES)
    edges: Tensor  # (B, 2E, EDGE_FEATURES)
    meta: Tensor  # (META_FEATURES,)
    mask: Tensor  # (B, G * G) bool
    current: Tensor  # (B,) index of the cell being placed
    src: Tensor  # (2E,) directed edges i -> j (aggregated at i)
    dst: Tensor
    agg: Tensor  # (N, 2E): mean over the edges leaving each node


def cat_observations(items: list[Observation]) -> Observation:
    """Concatenate observations of one netlist along the batch (e.g. several steps)."""
    first = items[0]
    return Observation(
        maps=torch.cat([o.maps for o in items]),
        nodes=torch.cat([o.nodes for o in items]),
        edges=torch.cat([o.edges for o in items]),
        meta=first.meta,
        mask=torch.cat([o.mask for o in items]),
        current=torch.cat([o.current for o in items]),
        src=first.src,
        dst=first.dst,
        agg=first.agg,
    )


class NetlistGraph:
    """Device tensors of a netlist used for graph features (shared with pre-training)."""

    def __init__(self, netlist: LayoutNetlist, proxy: LayoutProxy, j_norm: float) -> None:
        dev = proxy.device
        n = netlist.n_nodes
        e = netlist.edges
        self.n = n
        self.proxy = proxy
        self.j_norm = j_norm
        src = np.concatenate([e[:, 0], e[:, 1]])
        dst = np.concatenate([e[:, 1], e[:, 0]])
        self.src = torch.as_tensor(src, dtype=torch.long, device=dev)
        self.dst = torch.as_tensor(dst, dtype=torch.long, device=dev)
        degree = np.bincount(src, minlength=n).astype(np.float32)
        agg = np.zeros((n, len(src)), dtype=np.float32)
        agg[src, np.arange(len(src))] = 1.0 / degree[src]
        self.agg = torch.as_tensor(agg, device=dev)
        self.degree = torch.as_tensor(degree, device=dev)
        intended = np.zeros((n, n), dtype=bool)
        intended[e[:, 0], e[:, 1]] = True
        intended |= intended.T
        self.intended = torch.as_tensor(intended, device=dev)
        self.unintended = proxy.unintended
        kinds = netlist.kinds
        self.kind = torch.as_tensor(
            np.stack([kinds == DATA, kinds != DATA], axis=1).astype(np.float32), device=dev
        )

    def features(
        self, pos: Tensor, placed: Tensor, current: int | None, half_size: float
    ) -> tuple[Tensor, Tensor]:
        """Node and edge features for positions (B, N, 2) in pitch units; ``placed`` (B, N)."""
        B, n = placed.shape
        dev = pos.device
        diff = pos[:, :, None, :] - pos[:, None, :, :]
        J = self.proxy.coupling(diff).abs() / self.j_norm  # (B, N, N)
        both = placed[:, :, None] & placed[:, None, :]
        partners = both & self.intended
        others = both & self.unintended
        weakest = torch.where(partners, J, torch.full_like(J, float("inf"))).min(dim=2).values
        has_partner = torch.isfinite(weakest)
        weakest = torch.where(has_partner, _lognorm(weakest, -3.0, 1.0), torch.zeros_like(weakest))
        load = torch.where(others, J, torch.zeros_like(J)).sum(dim=2)
        load = torch.where(placed, _lognorm(load + 1e-4, -4.0, 1.0), torch.zeros_like(load))
        progress = (placed[:, None, :] & self.intended).sum(dim=2) / self.degree
        is_current = torch.zeros(B, n, device=dev)
        if current is not None:
            is_current[:, current] = 1.0
        xy = torch.where(placed[..., None], pos / half_size, torch.zeros_like(pos))
        nodes = torch.cat(
            [
                self.kind.expand(B, -1, -1),
                placed.float()[..., None],
                is_current[..., None],
                xy,
                progress[..., None],
                weakest[..., None],
                load[..., None],
            ],
            dim=-1,
        )
        s, d = self.src, self.dst
        on = both[:, s, d]
        disp = pos[:, d] - pos[:, s]
        r = torch.linalg.vector_norm(disp, dim=-1).clamp_min(1e-6)
        cos2 = ((disp @ self.proxy.field[:2]) / r) ** 2
        edges = torch.stack(
            [
                on.float(),
                torch.where(on, _lognorm(J[:, s, d], -3.0, 1.0), torch.zeros_like(r)),
                torch.where(on, cos2, torch.zeros_like(r)),
                torch.where(on, (r / 3.0).clamp(max=2.0), torch.zeros_like(r)),
            ],
            dim=-1,
        )
        return nodes, edges


def canvas_geometry(netlist: LayoutNetlist, canvas: CanvasConfig) -> tuple[int, float]:
    """Grid size G and grid cell size (pitch units) for a netlist."""
    p = netlist.physics
    r_min = p.min_spacing_m / p.reference_pitch_m
    cell = r_min / canvas.grid_per_spacing
    ref = netlist.regular_positions(p.reference_pitch_m) / p.reference_pitch_m
    extent = float(np.max(ref.max(axis=0) - ref.min(axis=0))) + 1.0
    side = canvas.canvas_factor * extent
    grid = math.ceil(side / cell)
    if grid > canvas.max_grid:
        grid = canvas.max_grid
        cell = side / grid
    return grid, cell


class PlacementEnv:
    """``B`` parallel placements of one netlist (call :meth:`reset` first)."""

    def __init__(
        self,
        netlist: LayoutNetlist,
        canvas: CanvasConfig | None = None,
        device: torch.device | str = "cpu",
        area_weight: float = 0.1,
    ) -> None:
        canvas = canvas or CanvasConfig()
        self.netlist = netlist
        self.device = torch.device(device)
        self.proxy = LayoutProxy(netlist, self.device, ProxyWeights(area=area_weight))
        p = netlist.physics
        self.r_min = p.min_spacing_m / p.reference_pitch_m
        self.grid, self.cell = canvas_geometry(netlist, canvas)
        G, dev = self.grid, self.device
        self.coords = (torch.arange(G, device=dev, dtype=torch.float32) - (G - 1) / 2) * self.cell
        self.half_size = G * self.cell / 2
        d = torch.arange(-(G - 1), G, device=dev, dtype=torch.float32) * self.cell
        dy, dx = torch.meshgrid(d, d, indexing="ij")
        disp = torch.stack([dx, dy], dim=-1)
        if p.coupling_law == "dipolar":
            self.j_norm = float(self.proxy.dipolar_hz)
        else:
            self.j_norm = float(max(p.exchange_reference_hz, 1e-30))
        coupling = self.proxy.coupling(disp).abs() / self.j_norm
        coupling[G - 1, G - 1] = 0.0
        dist = torch.linalg.vector_norm(disp, dim=-1)
        self.k_coupling = coupling
        self.k_blocked = dist < self.r_min - 1e-6
        self.k_reach = dist <= canvas.reach_pitches + 1e-6
        self.graph = NetlistGraph(netlist, self.proxy, self.j_norm)
        order = [int(k) for k in netlist.order]
        self.order = order
        rank = {node: t for t, node in enumerate(order)}
        partners: list[list[int]] = [[] for _ in range(netlist.n_nodes)]
        for a, b in netlist.edges:
            partners[int(a)].append(int(b))
            partners[int(b)].append(int(a))
        self.placed_partners = [
            sorted(q for q in partners[node] if rank[q] < t) for t, node in enumerate(order)
        ]
        self.is_data = torch.as_tensor(netlist.kinds == DATA, device=dev)
        self.meta = torch.as_tensor(metadata_vector(netlist, G, self.cell, self.j_norm), device=dev)
        ys, xs = torch.meshgrid(self.coords, self.coords, indexing="ij")
        self.xy_maps = torch.stack([xs, ys]) / self.half_size
        self.batch = 0
        self.t = 0

    # ------------------------------------------------------------------ state
    @property
    def n_steps(self) -> int:
        """Decisions per episode (the first cell is placed at the centre)."""
        return self.netlist.n_nodes - 1

    @property
    def done(self) -> bool:
        return self.t >= self.netlist.n_nodes

    @property
    def current(self) -> int:
        return self.order[self.t]

    def _gather(self, kernel: Tensor, rc: Tensor) -> Tensor:
        """Kernel maps centred on grid cells ``rc`` (B, k, 2) -> (B, k, G, G)."""
        G = self.grid
        ar = torch.arange(G, device=self.device)
        ir = ar[None, None, :] - rc[..., 0:1] + (G - 1)
        ic = ar[None, None, :] - rc[..., 1:2] + (G - 1)
        return kernel[ir[..., :, None], ic[..., None, :]]

    def reset(self, batch: int) -> None:
        G, n, dev = self.grid, self.netlist.n_nodes, self.device
        self.batch = batch
        self.rc = torch.zeros(batch, n, 2, dtype=torch.long, device=dev)
        self.placed = torch.zeros(batch, n, dtype=torch.bool, device=dev)
        self.occ = torch.zeros(batch, G, G, device=dev)
        self.occ_data = torch.zeros(batch, G, G, device=dev)
        self.blocked = torch.zeros(batch, G, G, dtype=torch.bool, device=dev)
        self.load = torch.zeros(batch, G, G, device=dev)
        self.t = 0
        centre = G // 2
        self.step(torch.full((batch,), centre * G + centre, dtype=torch.long, device=dev))

    def step(self, actions: Tensor) -> None:
        """Place the current cell at grid cells ``actions`` (B,) (flat indices)."""
        if self.done:
            raise RuntimeError("episode finished; call reset()")
        G, node = self.grid, self.current
        b = torch.arange(self.batch, device=self.device)
        r, c = actions // G, actions % G
        self.rc[:, node, 0], self.rc[:, node, 1] = r, c
        self.placed[:, node] = True
        self.occ[b, r, c] = 1.0
        if bool(self.is_data[node]):
            self.occ_data[b, r, c] = 1.0
        rc = self.rc[:, node : node + 1]
        self.blocked |= self._gather(self.k_blocked, rc)[:, 0]
        self.load += self._gather(self.k_coupling, rc)[:, 0]
        self.t += 1

    def positions(self) -> Tensor:
        """Positions (B, N, 2) in pitch units (unplaced cells at the origin)."""
        return torch.stack([self.coords[self.rc[..., 1]], self.coords[self.rc[..., 0]]], dim=-1)

    def positions_m(self) -> np.ndarray:
        return self.positions().cpu().numpy().astype(np.float64) * self.proxy.pitch

    def evaluate(self) -> dict[str, Tensor]:
        """Proxy metrics of the finished placements."""
        if not self.done:
            raise RuntimeError("placement not finished")
        return self.proxy.evaluate_units(self.positions())

    # ------------------------------------------------------------ observation
    def valid_mask(self) -> Tensor:
        partners = self.placed_partners[self.t]
        free = ~self.blocked
        if not partners:
            return free.flatten(1)
        reach = self._gather(self.k_reach, self.rc[:, partners]).any(dim=1)
        mask = (free & reach).flatten(1)
        empty = ~mask.any(dim=1)
        if bool(empty.any()):
            mask[empty] = free.flatten(1)[empty]
        return mask

    def observation(self) -> Observation:
        B, G = self.batch, self.grid
        partners = self.placed_partners[self.t]
        mask = self.valid_mask()
        if partners:
            pj = self._gather(self.k_coupling, self.rc[:, partners])  # (B, k, G, G)
            weakest = _lognorm(pj.min(dim=1).values, -3.0, 1.0)
            load = (self.load - pj.sum(dim=1)).clamp_min(0.0)
            within = self._gather(self.k_reach, self.rc[:, partners]).float().mean(dim=1)
        else:
            weakest = torch.zeros(B, G, G, device=self.device)
            load = self.load
            within = torch.zeros(B, G, G, device=self.device)
        maps = torch.stack(
            [
                self.occ,
                self.occ_data,
                mask.view(B, G, G).float(),
                weakest,
                _lognorm(load + 1e-4, -4.0, 1.0),
                within,
                self.xy_maps[0].expand(B, -1, -1),
                self.xy_maps[1].expand(B, -1, -1),
            ],
            dim=1,
        )
        nodes, edges = self.graph.features(
            self.positions(), self.placed, self.current, self.half_size
        )
        return Observation(
            maps=maps,
            nodes=nodes,
            edges=edges,
            meta=self.meta,
            mask=mask,
            current=torch.full((B,), self.current, dtype=torch.long, device=self.device),
            src=self.graph.src,
            dst=self.graph.dst,
            agg=self.graph.agg,
        )

    @torch.no_grad()
    def random_rollout(self, batch: int, generator: torch.Generator | None = None) -> Tensor:
        """Uniformly random valid placements; returns positions (B, N, 2) in pitch units."""
        self.reset(batch)
        while not self.done:
            weights = self.valid_mask().float()
            actions = torch.multinomial(weights, 1, generator=generator).squeeze(1)
            self.step(actions)
        return self.positions()
