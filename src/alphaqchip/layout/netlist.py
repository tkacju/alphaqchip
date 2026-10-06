"""Qubit netlist of one architecture for layout: a rotated surface-code patch of its cells.

The AlphaChip analogue of a chip netlist (Mirhoseini et al., arXiv:2004.10746):
nodes are the 2 d^2 - 1 qubit cells of a distance-d rotated surface-code patch
(d^2 data cells, d^2 - 1 measure cells), edges are the couplings the syndrome
schedule needs (each measure cell with the data cells at its face corners).
Every other pair of cells is an *unintended* pair whose always-on coupling is
crosstalk.

:class:`LayoutPhysics` holds what the placement proxy needs: the coupling law
of the architecture's inter-cell link, the processor spin's T1/T2, the control
error of the entangling gate, the rest of the cell's error budget and round
time from the pipeline, and the surface-code law (circuit-level calibrated when
the evaluation has one). Positions are in metres in the chip plane (z = 0); the
magnetic field direction is a unit vector.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass, replace
from typing import Any, Literal

import numpy as np
import numpy.typing as npt

from alphaqchip.core.enums import CouplingMechanism, OperationKind
from alphaqchip.spin.tensors import dipolar_prefactor_ee

FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int64]

DATA, MEASURE = 0, 1


def rotated_surface_code(distance: int) -> tuple[FloatArray, IntArray, IntArray]:
    """Standard rotated surface-code patch in units of the data-qubit spacing.

    Returns (positions (N, 2), kinds (N,), edges (E, 2) as (measure, data)). Data
    cells sit at integer (i, j); measure cells at face centres (i + 1/2, j + 1/2):
    all (d-1)^2 interior faces plus the weight-2 boundary faces of the X type on
    the top and bottom boundaries and of the Z type on the left and right
    (X faces where i + j is even), d^2 - 1 in total.
    """
    if distance < 3 or distance % 2 == 0:
        raise ValueError("distance must be odd and >= 3")
    d = distance
    data = [(i, j) for j in range(d) for i in range(d)]
    index = {pos: k for k, pos in enumerate(data)}
    faces = []
    for j in range(-1, d):
        for i in range(-1, d):
            corners = [(i + a, j + b) for a in (0, 1) for b in (0, 1)]
            inside = [c for c in corners if c in index]
            x_type = (i + j) % 2 == 0
            if len(inside) == 4:
                faces.append(((i + 0.5, j + 0.5), inside))
            elif len(inside) == 2:
                top_bottom = j in (-1, d - 1)
                if (x_type and top_bottom) or (not x_type and not top_bottom):
                    faces.append(((i + 0.5, j + 0.5), inside))
    positions = [(float(x), float(y)) for x, y in data] + [centre for centre, _ in faces]
    kinds = [DATA] * len(data) + [MEASURE] * len(faces)
    edges = [(len(data) + f, index[c]) for f, (_, inside) in enumerate(faces) for c in inside]
    return (
        np.asarray(positions, dtype=float),
        np.asarray(kinds, dtype=np.int64),
        np.asarray(edges, dtype=np.int64),
    )


def bfs_order(n_nodes: int, edges: IntArray, positions: FloatArray) -> IntArray:
    """Placement order: breadth-first over the intended couplings from the node nearest
    the patch centre (connected nodes are placed close in sequence, as the paper's
    topological ordering)."""
    adjacency: list[list[int]] = [[] for _ in range(n_nodes)]
    for a, b in edges:
        adjacency[int(a)].append(int(b))
        adjacency[int(b)].append(int(a))
    centre = positions.mean(axis=0)
    start = int(np.argmin(np.linalg.norm(positions - centre, axis=1)))
    order, seen, queue = [], {start}, deque([start])
    while queue:
        node = queue.popleft()
        order.append(node)
        for nb in sorted(adjacency[node], key=lambda k: np.linalg.norm(positions[k] - centre)):
            if nb not in seen:
                seen.add(nb)
                queue.append(nb)
    order += [k for k in range(n_nodes) if k not in seen]
    return np.asarray(order, dtype=np.int64)


@dataclass(frozen=True)
class LayoutPhysics:
    coupling_law: Literal["dipolar", "exchange"]
    dipolar_prefactor_hz_m3: float  # (mu0/4 pi) g1 g2 muB^2 / h
    field_direction: tuple[float, float, float]  # unit vector, chip plane = xy
    T1_s: float  # processor spin (decoherence during the link gate)
    T2_s: float
    T1_data_s: float  # data carrier (idle error per round), e.g. a nuclear memory
    T2_data_s: float
    control_error_2q: float  # of the inter-cell link gate
    gate_crosstalk: float  # declared crosstalk of the link gate (drive crosstalk), composed in
    p_2q_other: float  # rest of the cell's two-qubit sequence (e.g. e-n transfers)
    t_2q_other_s: float
    p_1q: float
    p_meas: float
    p_reset: float
    t_round_other_s: float  # round time without the entangling layers
    reference_pitch_m: float  # coupling distance of the regular layout
    min_spacing_m: float
    qec_threshold: float  # surface-code law in p_eff units
    qec_prefactor: float
    weights: tuple[float, float, float, float, float]  # w_1q, w_2q, w_meas, w_reset, w_idle
    reference_coupling_hz: float = float("nan")  # the design's link strength (median, |J|)
    exchange_reference_hz: float = 0.0  # exchange law: J(r) = J_ref exp(-(r - r_ref) / lam)
    exchange_decay_m: float = 1e-10
    gate_layers: int = 4  # CNOT layers per syndrome round
    crosstalk_suppression: float = 1e-3  # TOY: residual fraction of always-on ZZ after decoupling
    # where the pipeline puts per-round crosstalk: the toy cell-noise stage composes it into
    # the two-qubit error, the circuit-level stage applies it to the data like idling
    crosstalk_channel: Literal["2q", "idle"] = "2q"
    law_source: str = "toy"


@dataclass(frozen=True)
class LayoutNetlist:
    name: str
    distance: int
    kinds: IntArray
    edges: IntArray  # (measure, data) pairs that must couple
    unit_positions: FloatArray  # regular layout in units of the data spacing
    order: IntArray
    physics: LayoutPhysics

    @property
    def n_nodes(self) -> int:
        return len(self.kinds)

    def regular_positions(self, pitch_m: float, angle_rad: float = 0.0) -> FloatArray:
        """Regular layout with measure-data coupling distance ``pitch_m``, rotated in-plane by
        ``angle_rad``, centred at the origin."""
        data_spacing = pitch_m * np.sqrt(2.0)
        p = (self.unit_positions - self.unit_positions.mean(axis=0)) * data_spacing
        c, s = np.cos(angle_rad), np.sin(angle_rad)
        return p @ np.array([[c, s], [-s, c]])

    def with_physics(self, **changes: Any) -> LayoutNetlist:
        return replace(self, physics=replace(self.physics, **changes))


def _median(evaluation: Any, key: str, unit: str | None = None) -> float:
    est = evaluation.outputs.get(key)
    if est is None:
        raise KeyError(f"evaluation has no output {key!r}")
    return float(est.statistic("median", unit))


def link_coupling(candidate: Any) -> tuple[Any, Any]:
    """The cell's inter-cell entangling operation and its (dipolar or exchange) coupling."""
    cell = candidate.cell
    link_op = next(
        (
            op
            for name in cell.two_qubit_gate
            if (op := candidate.operation(name)).intercell and op.coupling is not None
        ),
        None,
    )
    if link_op is None or link_op.kind is not OperationKind.GATE_2Q:
        raise ValueError(f"{candidate.name}: no near-field inter-cell gate to lay out")
    coupling = candidate.coupling(link_op.coupling)
    if coupling.mechanism not in (CouplingMechanism.MAGNETIC_DIPOLAR, CouplingMechanism.EXCHANGE):
        raise ValueError(f"{candidate.name}: layout supports dipolar or exchange links only")
    return link_op, coupling


def netlist_from_evaluation(
    candidate: Any,
    evaluation: Any,
    *,
    distance: int | None = None,
    field_direction: tuple[float, float, float] | None = None,
    min_spacing_fraction: float = 0.5,
    min_spacing_m: float | None = None,
    crosstalk_suppression: float = 1e-3,
    exchange_decay_m: float = 1e-10,
    weights: tuple[float, float, float, float, float] = (0.1, 0.5, 0.15, 0.1, 0.15),
    toy_law: tuple[float, float] = (0.01, 0.1),
) -> LayoutNetlist:
    """Netlist for ``candidate`` using medians of its pipeline ``evaluation``.

    The inter-cell coupling comes from the cell's intercell two-qubit operation. The
    default field direction reproduces the declared angle between the coupling and
    the field for every in-plane pair (90 degrees: field out of the plane).
    """
    cell = candidate.cell
    link_op, coupling = link_coupling(candidate)
    processor = cell.ancilla_component or cell.data_component
    comp = candidate.component(processor)
    g = comp.spin.g_iso.value if comp.spin is not None and comp.spin.g_iso is not None else 2.0023
    if evaluation.outputs.get(f"coupling.{coupling.id}.distance"):
        pitch = _median(evaluation, f"coupling.{coupling.id}.distance", "m")
    elif coupling.distance is not None:
        pitch = coupling.distance.magnitude("m")
    elif candidate.integration.cell_pitch is not None:
        pitch = candidate.integration.cell_pitch.magnitude("m")
    else:
        raise ValueError(f"{candidate.name}: link has no distance and the cell no pitch")
    strength = _median(evaluation, f"coupling.{coupling.id}.strength", "Hz")
    declared = np.deg2rad(coupling.angle_to_field_deg if coupling.angle_to_field_deg else 90.0)
    if field_direction is None:  # every in-plane pair at the declared angle to the field
        field_direction = (float(np.cos(declared)), 0.0, float(np.sin(declared)))
    # anchor the dipolar law to the design's coupling strength at the reference geometry
    # (a measured or declared strength wins over the bare point-dipole value)
    bare = dipolar_prefactor_ee(g, g) * abs(1.0 - 3.0 * np.cos(declared) ** 2) / pitch**3
    anchor = abs(strength) / bare if bare > 0 else 1.0
    b = np.asarray(field_direction, dtype=float)
    b = b / np.linalg.norm(b)
    d = distance or candidate.qec.distance
    t_2q = _median(evaluation, "noise.t_2q", "s")
    p_2q_cell = _median(evaluation, "noise.p_2q")
    p_link = _median(evaluation, f"op.{link_op.name}.error")
    t_link = _median(evaluation, f"op.{link_op.name}.duration", "s")
    circuit = "qec.circuit.threshold" in evaluation.outputs
    if circuit:
        threshold = _median(evaluation, "qec.circuit.threshold")
        prefactor = _median(evaluation, "qec.circuit.prefactor")
        source = "circuit-level (Stim + PyMatching)"
    else:
        threshold, prefactor = toy_law
        source = "toy"
    physics = LayoutPhysics(
        coupling_law="dipolar"
        if coupling.mechanism is CouplingMechanism.MAGNETIC_DIPOLAR
        else "exchange",
        dipolar_prefactor_hz_m3=dipolar_prefactor_ee(g, g) * anchor,
        field_direction=(float(b[0]), float(b[1]), float(b[2])),
        T1_s=_median(evaluation, f"comp.{processor}.T1", "s"),
        T2_s=_median(evaluation, f"comp.{processor}.T2_eff", "s"),
        T1_data_s=_median(evaluation, f"comp.{cell.data_component}.T1", "s"),
        T2_data_s=_median(evaluation, f"comp.{cell.data_component}.T2_eff", "s"),
        control_error_2q=float(link_op.control_error.value) if link_op.control_error else 0.0,
        gate_crosstalk=float(link_op.crosstalk.value) if link_op.crosstalk else 0.0,
        p_2q_other=float(np.clip(1.0 - (1.0 - p_2q_cell) / (1.0 - p_link), 0.0, 1.0)),
        t_2q_other_s=max(t_2q - t_link, 0.0),
        p_1q=_median(evaluation, "noise.p_1q"),
        p_meas=_median(evaluation, "noise.p_meas"),
        p_reset=_median(evaluation, "noise.p_reset"),
        t_round_other_s=max(_median(evaluation, "noise.t_round", "s") - 4 * t_2q, 0.0),
        reference_pitch_m=pitch,
        min_spacing_m=min_spacing_m if min_spacing_m is not None else min_spacing_fraction * pitch,
        qec_threshold=threshold,
        qec_prefactor=prefactor,
        weights=weights,
        reference_coupling_hz=abs(strength),
        exchange_reference_hz=abs(strength),
        exchange_decay_m=exchange_decay_m,
        crosstalk_suppression=crosstalk_suppression,
        crosstalk_channel="idle" if circuit else "2q",
        law_source=source,
    )
    unit, kinds, edges = rotated_surface_code(d)
    return LayoutNetlist(
        name=candidate.name,
        distance=d,
        kinds=kinds,
        edges=edges,
        unit_positions=unit,
        order=bfs_order(len(kinds), edges, unit),
        physics=physics,
    )


def randomized(netlist: LayoutNetlist, rng: np.random.Generator) -> LayoutNetlist:
    """Domain randomisation for pre-training and transfer: field direction (in or out of
    plane, any azimuth), coupling strength versus decoherence, the other error rates and
    the decoupling residual within an order of magnitude."""
    p = netlist.physics
    polar = rng.choice([0.0, rng.uniform(0.0, np.pi / 2), np.pi / 2])
    azimuth = rng.uniform(0.0, np.pi)
    field = (
        float(np.sin(polar) * np.cos(azimuth)),
        float(np.sin(polar) * np.sin(azimuth)),
        float(np.cos(polar)),
    )
    factor = lambda lo, hi: float(np.exp(rng.uniform(np.log(lo), np.log(hi))))  # noqa: E731
    coherence = factor(0.3, 3.0)
    return netlist.with_physics(
        field_direction=field,
        T2_s=p.T2_s * coherence,
        T1_s=p.T1_s * coherence,
        T2_data_s=p.T2_data_s * coherence,
        T1_data_s=p.T1_data_s * coherence,
        p_1q=min(p.p_1q * factor(0.3, 3.0), 0.5),
        p_meas=min(p.p_meas * factor(0.3, 3.0), 0.5),
        p_reset=min(p.p_reset * factor(0.3, 3.0), 0.5),
        t_round_other_s=p.t_round_other_s * factor(0.3, 3.0),
        crosstalk_suppression=p.crosstalk_suppression * factor(0.1, 10.0),
    )
