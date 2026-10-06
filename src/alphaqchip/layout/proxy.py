"""Fast physics proxy of a placement (the AlphaChip reward function, for qubits).

For a batch of placements (positions, metres) it computes with the pipeline's
formulas, vectorised in torch so it runs on CPU, Apple (MPS) or CUDA GPUs:

* the cell's two-qubit step = the pipeline's non-link part (e.g. electron-nuclear
  transfers, from the evaluation) composed with the link gate, which depends on the
  layout;
* intended couplings (surface-code CNOT pairs): dipolar
  J = D (1 - 3 cos^2 theta) / r^3 (theta to the field) or exchange
  J = J_ref exp(-(r - r_ref) / lam); CZ time 1 / (2 |J|)
  (``control.gates.cz_duration_from_ising``); gate error from decoherence of both
  spins (``coherence_limited_infidelity``), the control error and the gate's declared
  drive crosstalk, composed as in the pipeline;
* round time: the rest of the cell's round plus ``gate_layers`` times the slowest
  coupling (layers are synchronous); data idle error over the round
  (``spin.noise.idle_process_infidelity``);
* crosstalk: every unintended pair keeps its always-on ZZ coupling for the round;
  dynamical decoupling leaves the fraction ``crosstalk_suppression`` (TOY, default
  1e-3) of the conditional phase 2 pi |J| t_round; error sin^2(phase / 2), combined
  per cell and averaged. It enters where the pipeline puts ``noise.p_crosstalk``
  (``crosstalk_channel``): composed into the two-qubit error for the toy law, onto the
  data like idling for the circuit-level law. The pipeline's cell model does not
  compute geometric crosstalk (it uses the declared ``error_budget.crosstalk``); the
  layout's value is fed back there when a layout is verified (``layout.verify``);
* the TOY collapse to p_eff with the cell's other errors, and the surface-code law
  in the design's p_eff units: ``margin = log10(p_eff / p_th)`` (negative below
  threshold, never saturates) and ``log10_p_L``;
* area: bounding box of the cell centres plus one pitch, relative to the regular
  layout.

cost = margin + area_weight * (area - 1); reward = -cost (one number per placement,
given at the end of an episode as in the paper). Internally lengths are in units of
the reference pitch (float32 safe at nanometre scales).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import torch

from alphaqchip.layout.netlist import LayoutNetlist

Tensor = torch.Tensor


@dataclass(frozen=True)
class ProxyWeights:
    area: float = 0.1
    max_gate_time_s: float = 1.0  # caps 1 / |J| where a coupling vanishes


def resolve_device(name: str = "auto") -> torch.device:
    if name != "auto":
        return torch.device(name)
    if torch.cuda.is_available():
        return torch.device("cuda")
    if torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def _idle(t: Tensor, T1: float, T2: float) -> Tensor:
    """Pauli-twirled idle error p_x + p_y + p_z (``spin.noise.idle_process_infidelity``)."""
    p_amp = -torch.expm1(-t / T1)
    pz = torch.clamp(-0.5 * torch.expm1(-t / T2) - 0.25 * p_amp, min=0.0)
    return 0.5 * p_amp + pz


class LayoutProxy:
    """Batched placement cost of one netlist on one device."""

    def __init__(
        self,
        netlist: LayoutNetlist,
        device: torch.device | str = "cpu",
        weights: ProxyWeights | None = None,
    ) -> None:
        self.netlist = netlist
        self.device = torch.device(device)
        self.weights = weights or ProxyWeights()
        p = netlist.physics
        n = netlist.n_nodes
        self.edges = torch.as_tensor(netlist.edges, dtype=torch.long, device=self.device)
        intended = np.zeros((n, n), dtype=bool)
        intended[netlist.edges[:, 0], netlist.edges[:, 1]] = True
        intended |= intended.T
        unintended = ~intended & ~np.eye(n, dtype=bool)
        self.unintended = torch.as_tensor(unintended, device=self.device)
        self.field = torch.tensor(p.field_direction, dtype=torch.float32, device=self.device)
        self.physics = p
        self.pitch = p.reference_pitch_m
        # coupling prefactors in pitch units: J = D_n (1 - 3 cos^2) / r_n^3, J_ref exp(-...)
        self.dipolar_hz = p.dipolar_prefactor_hz_m3 / self.pitch**3
        self.decay = p.exchange_decay_m / self.pitch
        reference = netlist.regular_positions(self.pitch) / self.pitch
        span = reference.max(axis=0) - reference.min(axis=0) + 1.0
        self.reference_area = float(span[0] * span[1])

    # -------------------------------------------------------------- physics
    def coupling(self, displacement: Tensor) -> Tensor:
        """Coupling (Hz, signed) for displacement vectors (..., 2) in pitch units."""
        p = self.physics
        r = torch.linalg.vector_norm(displacement, dim=-1).clamp_min(1e-6)
        if p.coupling_law == "dipolar":
            cos = (displacement @ self.field[:2]) / r  # field component in the plane
            return self.dipolar_hz * (1.0 - 3.0 * cos**2) / r**3
        return p.exchange_reference_hz * torch.exp(-(r - 1.0) / self.decay)

    def __call__(self, positions: Tensor, *, details: bool = False) -> dict[str, Tensor]:
        """Metrics for placements ``positions`` of shape (B, N, 2) in metres."""
        return self.evaluate_units(positions.to(self.device, torch.float32) / self.pitch, details)

    def evaluate_units(self, pos: Tensor, details: bool = False) -> dict[str, Tensor]:
        """Metrics for placements (B, N, 2) in units of the reference pitch."""
        p, w = self.physics, self.weights
        diff = pos[:, :, None, :] - pos[:, None, :, :]  # (B, N, N, 2)
        J = self.coupling(diff)
        J_edge = J[:, self.edges[:, 0], self.edges[:, 1]]  # (B, E)
        t2q = torch.clamp(0.5 / J_edge.abs().clamp_min(1e-30), max=w.max_gate_time_s)
        idle_2q = _idle(t2q, p.T1_s, p.T2_s)
        process = 1.0 - (1.0 - idle_2q) ** 2  # both spins
        decoherence = process * 4.0 / 5.0  # average gate infidelity, d = 4
        keep = (1.0 - p.control_error_2q) * (1.0 - p.gate_crosstalk)
        p2q_edge = 1.0 - keep * (1.0 - decoherence)
        p_2q = 1.0 - (1.0 - p.p_2q_other) * (1.0 - p2q_edge.mean(dim=1))
        t_round = p.t_round_other_s + p.gate_layers * (p.t_2q_other_s + t2q.max(dim=1).values)
        p_idle = _idle(t_round, p.T1_data_s, p.T2_data_s)  # the data carrier idles
        phase = 2.0 * math.pi * J.abs() * t_round[:, None, None] * p.crosstalk_suppression
        p_pair = torch.where(self.unintended, torch.sin(0.5 * phase) ** 2, torch.zeros_like(phase))
        log_keep = torch.log1p(-p_pair.clamp(max=1.0 - 1e-7)).sum(dim=2)  # per cell
        p_xt_cell = -torch.expm1(log_keep)
        p_xt = p_xt_cell.mean(dim=1)
        if p.crosstalk_channel == "2q":
            p_2q_total, p_idle_total = 1.0 - (1.0 - p_2q) * (1.0 - p_xt), p_idle
        else:
            p_2q_total, p_idle_total = p_2q, 1.0 - (1.0 - p_idle) * (1.0 - p_xt)
        w1, w2, wm, wr, wi = p.weights
        p_eff = w1 * p.p_1q + w2 * p_2q_total + wm * p.p_meas + wr * p.p_reset + wi * p_idle_total
        margin = torch.log10(p_eff / p.qec_threshold)
        exponent = (self.netlist.distance + 1) / 2.0
        log_pl = torch.clamp(math.log10(p.qec_prefactor) + exponent * margin, max=math.log10(0.5))
        span = pos.max(dim=1).values - pos.min(dim=1).values + 1.0
        area = span[:, 0] * span[:, 1] / self.reference_area
        cost = margin + w.area * (area - 1.0)
        out = {
            "cost": cost,
            "reward": -cost,
            "margin": margin,
            "log10_p_L": log_pl,
            "p_eff": p_eff,
            "p_2q": p_2q,
            "p_crosstalk": p_xt,
            "p_idle": p_idle,
            "t_round": t_round,
            "area": area,
            "J_edge_median": J_edge.abs().median(dim=1).values,
            "J_edge_min": J_edge.abs().min(dim=1).values,
        }
        if details:
            dist = torch.linalg.vector_norm(diff, dim=-1)
            out["J_edge"] = J_edge
            out["edge_distance_m"] = dist[:, self.edges[:, 0], self.edges[:, 1]] * self.pitch
            off = torch.where(self.unintended, dist, torch.full_like(dist, float("inf")))
            out["min_unintended_distance_m"] = off.flatten(1).min(dim=1).values * self.pitch
            out["min_distance_m"] = (
                dist + torch.eye(dist.shape[1], device=dist.device) * 1e9
            ).flatten(1).min(1).values * self.pitch
            out["p_crosstalk_cell"] = p_xt_cell
        return out

    def evaluate_np(self, positions: np.ndarray, details: bool = False) -> dict[str, np.ndarray]:
        """Convenience wrapper: numpy (N, 2) or (B, N, 2) in metres, numpy metrics out."""
        arr = np.asarray(positions, dtype=np.float64) / self.pitch
        batch = arr[None] if arr.ndim == 2 else arr
        out = self.evaluate_units(
            torch.as_tensor(batch, dtype=torch.float32, device=self.device), details
        )
        return {k: v.detach().cpu().numpy() for k, v in out.items()}
