"""Baseline layouts the agent must beat (the paper compares with SA and human/EDA layouts).

* ``regular``: the standard rotated-surface-code lattice at the design's pitch.
* ``lattice``: the best *affine* lattice: the regular lattice scaled, rotated,
  stretched and sheared (4 parameters), rescaled to respect the minimum spacing;
  random search plus zooming refinement, all batched. This is the strong
  structured baseline (what a human designer would tune).
* ``anneal``: batched simulated annealing over continuous positions (single-cell
  Gaussian moves, jumps next to a coupling partner, swaps; Metropolis
  acceptance; geometric temperature and step schedules), rejecting moves that
  break the minimum spacing; from random placements or from another layout.
* ``greedy``: constructive heuristic on the agent's canvas and order: each cell
  goes where its weakest coupling to the placed partners is strongest, less a
  small penalty on the coupling load from placed non-partners (crosstalk).
* ``random``: uniformly random valid sequential placements on the agent's canvas.

All methods share the agent's canvas (a square of half-width ``bound`` around
the patch centre): lattices that do not fit are discarded and annealing moves
that leave it are rejected. All positions are in units of the reference pitch.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import torch

from alphaqchip.layout.env import PlacementEnv
from alphaqchip.layout.netlist import LayoutNetlist
from alphaqchip.layout.proxy import LayoutProxy

Tensor = torch.Tensor


@dataclass(frozen=True)
class LatticeParams:
    scale: float
    angle_rad: float
    aspect: float
    shear: float

    def to_dict(self) -> dict[str, float]:
        return {
            "scale": self.scale,
            "angle_deg": math.degrees(self.angle_rad),
            "aspect": self.aspect,
            "shear": self.shear,
        }


def _min_distance(pos: Tensor) -> Tensor:
    diff = pos[:, :, None, :] - pos[:, None, :, :]
    dist = torch.linalg.vector_norm(diff, dim=-1)
    eye = torch.eye(pos.shape[1], device=pos.device, dtype=torch.bool)
    return dist.masked_fill(eye, float("inf")).flatten(1).min(dim=1).values


def affine_lattices(
    netlist: LayoutNetlist, params: Tensor, r_min: float, device: torch.device
) -> Tensor:
    """Lattices for parameter rows (scale, angle, aspect, shear) -> (K, N, 2) pitch units.

    Each is rescaled up (if needed) so that no two cells are closer than ``r_min``.
    """
    base = netlist.unit_positions - netlist.unit_positions.mean(axis=0)
    base_t = torch.as_tensor(base * math.sqrt(2.0), dtype=torch.float32, device=device)
    scale, angle, aspect, shear = params.to(device, torch.float32).unbind(dim=1)
    c, s = torch.cos(angle), torch.sin(angle)
    sa = torch.sqrt(aspect)
    # A = scale * R(angle) @ diag(sqrt(a), 1/sqrt(a)) @ [[1, shear], [0, 1]]
    a11, a12 = sa, sa * shear
    a21, a22 = torch.zeros_like(sa), 1.0 / sa
    m11 = scale * (c * a11 - s * a21)
    m12 = scale * (c * a12 - s * a22)
    m21 = scale * (s * a11 + c * a21)
    m22 = scale * (s * a12 + c * a22)
    x = base_t[None, :, 0] * m11[:, None] + base_t[None, :, 1] * m12[:, None]
    y = base_t[None, :, 0] * m21[:, None] + base_t[None, :, 1] * m22[:, None]
    pos = torch.stack([x, y], dim=-1)
    factor = (r_min / _min_distance(pos)).clamp_min(1.0)
    return pos * factor[:, None, None]


def regular_layout(
    netlist: LayoutNetlist, scale: float = 1.0, angle_rad: float = 0.0
) -> np.ndarray:
    """Regular lattice in pitch units."""
    return netlist.regular_positions(scale, angle_rad)


def lattice_search(
    proxy: LayoutProxy,
    samples: int = 2048,
    rounds: int = 3,
    rng: np.random.Generator | None = None,
    max_scale: float = 3.0,
    bound: float = float("inf"),
) -> tuple[LatticeParams, np.ndarray, dict[str, float]]:
    """Best affine lattice under the proxy that fits in the square of half-width ``bound``.
    Returns (params, positions (N, 2), metrics)."""
    rng = rng or np.random.default_rng(0)
    netlist, dev = proxy.netlist, proxy.device
    p = netlist.physics
    r_min = p.min_spacing_m / p.reference_pitch_m
    low = np.array([np.log(r_min), 0.0, np.log(0.5), -0.6])
    high = np.array([np.log(max_scale), np.pi, np.log(2.0), 0.6])

    def to_params(u: np.ndarray) -> np.ndarray:
        return np.stack([np.exp(u[:, 0]), u[:, 1], np.exp(u[:, 2]), u[:, 3]], axis=1)

    seeds = np.array(
        [[0.0, a, 0.0, 0.0] for a in np.linspace(0.0, np.pi, 36, endpoint=False)]
        + [[np.log(s), 0.0, 0.0, 0.0] for s in np.geomspace(r_min, max_scale, 24)]
    )
    u = np.concatenate([seeds, rng.uniform(low, high, size=(samples, 4))])
    best_u: np.ndarray | None = None
    best_cost = np.inf
    width = high - low
    for _ in range(rounds + 1):
        params = torch.as_tensor(to_params(u), dtype=torch.float32)
        pos = affine_lattices(netlist, params, r_min, dev)
        with torch.no_grad():
            cost = proxy.evaluate_units(pos)["cost"].cpu().numpy()
        fits = (pos.abs().flatten(1).max(dim=1).values <= bound).cpu().numpy()
        cost = np.where(fits, cost, np.inf)
        if not np.isfinite(cost).any():
            raise ValueError("no lattice fits in the canvas; increase canvas.canvas_factor")
        top = np.argsort(cost)[:16]
        if cost[top[0]] < best_cost:
            best_cost, best_u = float(cost[top[0]]), u[top[0]].copy()
        assert best_u is not None
        width = width / 3.0
        centres = u[top][rng.integers(0, len(top), size=samples)]
        u = np.clip(centres + rng.normal(0.0, 1.0, size=centres.shape) * width, low, high)
        u[:, 1] = np.mod(centres[:, 1] + rng.normal(0.0, width[1], size=len(u)), np.pi)
        u = np.concatenate([u, best_u[None]])
    assert best_u is not None
    params_best = to_params(best_u[None])[0]
    pos = affine_lattices(
        netlist, torch.as_tensor(params_best[None], dtype=torch.float32), r_min, dev
    )
    metrics = {k: float(v[0]) for k, v in _np(proxy.evaluate_units(pos)).items()}
    lattice = LatticeParams(*(float(x) for x in params_best))
    return lattice, pos[0].cpu().numpy().astype(np.float64), metrics


def _np(out: dict[str, Tensor]) -> dict[str, np.ndarray]:
    return {k: v.detach().cpu().numpy() for k, v in out.items()}


@torch.no_grad()
def anneal(
    proxy: LayoutProxy,
    init: np.ndarray | Tensor,
    steps: int = 4000,
    rng: np.random.Generator | None = None,
    t_start: float = 0.05,
    t_end: float = 5e-4,
    sigma_start: float = 0.3,
    sigma_end: float = 0.01,
    swap_probability: float = 0.1,
    partner_probability: float = 0.3,
    bound: float = float("inf"),
) -> tuple[np.ndarray, np.ndarray]:
    """Simulated annealing of K chains from ``init`` (K, N, 2) pitch units; moves must keep
    the minimum spacing and stay within the square of half-width ``bound``.

    Returns the best positions per chain (K, N, 2) and their costs (K,).
    """
    rng = rng or np.random.default_rng(0)
    dev = proxy.device
    p = proxy.physics
    r_min = p.min_spacing_m / p.reference_pitch_m
    pos = torch.as_tensor(np.asarray(init), dtype=torch.float32, device=dev).clone()
    if pos.dim() == 2:
        pos = pos[None]
    K, n, _ = pos.shape
    adjacency: list[list[int]] = [[] for _ in range(n)]
    for a, b in proxy.netlist.edges:
        adjacency[int(a)].append(int(b))
        adjacency[int(b)].append(int(a))
    width = max(len(x) for x in adjacency)
    partners = torch.as_tensor(
        [x + [x[0]] * (width - len(x)) for x in adjacency], dtype=torch.long, device=dev
    )
    degree = torch.as_tensor([len(x) for x in adjacency], device=dev)
    cost = proxy.evaluate_units(pos)["cost"]
    best_pos, best_cost = pos.clone(), cost.clone()
    ar = torch.arange(K, device=dev)
    for step in range(steps):
        frac = step / max(steps - 1, 1)
        temp = t_start * (t_end / t_start) ** frac
        sigma = sigma_start * (sigma_end / sigma_start) ** frac
        new = pos.clone()
        node = torch.as_tensor(rng.integers(0, n, size=K), device=dev)
        swap = torch.as_tensor(rng.random(K) < swap_probability, device=dev)
        other = torch.as_tensor(rng.integers(0, n, size=K), device=dev)
        moved = new[ar, node] + torch.as_tensor(
            rng.normal(0.0, sigma, size=(K, 2)), dtype=torch.float32, device=dev
        )
        # jump next to a random coupling partner, at a distance in [r_min, 1.5 pitch]
        jump = torch.as_tensor(rng.random(K) < partner_probability, device=dev)
        pick = (torch.as_tensor(rng.random(K), device=dev) * degree[node]).long()
        partner = partners[node, pick.clamp(max=width - 1)]
        radius = rng.uniform(r_min, max(1.5, r_min), size=K)
        phi = rng.uniform(0.0, 2.0 * np.pi, size=K)
        offset = torch.as_tensor(
            np.stack([radius * np.cos(phi), radius * np.sin(phi)], axis=1),
            dtype=torch.float32,
            device=dev,
        )
        moved = torch.where(jump[:, None], new[ar, partner] + offset, moved)
        a, b = new[ar, node].clone(), new[ar, other].clone()
        new[ar, node] = torch.where(swap[:, None], b, moved)
        new[ar, other] = torch.where(swap[:, None], a, new[ar, other])
        d = torch.linalg.vector_norm(new - new[ar, node][:, None, :], dim=-1)
        d[ar, node] = float("inf")
        inside = new[ar, node].abs().max(dim=1).values <= bound
        valid = swap | ((d.min(dim=1).values >= r_min) & inside)
        new_cost = proxy.evaluate_units(new)["cost"]
        delta = new_cost - cost
        accept_p = torch.exp(-delta.clamp_min(0.0) / temp)
        accept = valid & (
            torch.as_tensor(rng.random(K), dtype=torch.float32, device=dev) < accept_p
        )
        pos = torch.where(accept[:, None, None], new, pos)
        cost = torch.where(accept, new_cost, cost)
        better = cost < best_cost
        best_pos = torch.where(better[:, None, None], pos, best_pos)
        best_cost = torch.where(better, cost, best_cost)
    return best_pos.cpu().numpy().astype(np.float64), best_cost.cpu().numpy()


@torch.no_grad()
def greedy_coupling(env: PlacementEnv, crosstalk_weight: float = 0.1) -> Tensor:
    """Greedy constructive placement on the env's canvas; positions (N, 2) in pitch units."""
    env.reset(1)
    while not env.done:
        obs = env.observation()
        score = obs.maps[:, 3].flatten(1) - crosstalk_weight * obs.maps[:, 4].flatten(1)
        env.step(score.masked_fill(~obs.mask, -float("inf")).argmax(dim=1))
    return env.positions()[0]
