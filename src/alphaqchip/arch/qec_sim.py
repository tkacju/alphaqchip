"""Stage 3: memory experiments with the error channels of an architecture (Stim + PyMatching).

**Codes:**
- the rotated surface code, ``memory_x``, which is sensitive to the dominant Z errors;
- the phase-flip repetition code.

**Repetition code frame.** The phase-flip code is the bit-flip code in the Hadamard frame, so it
is simulated as Stim's bit-flip repetition memory with physical Z mapped to X. Physical bit flips
(X in the lab frame) are invisible to that code's observable but are logical errors of the
phase-flip code: d x p_x per round is added analytically.

**Channels** (per round unless stated; all from the Stage-1/2 models of the design point):
- **CZ (implemented as H-CZ-H for each CX):** a two-qubit depolarising part (coherent and
  leakage error), plus dephasing during the gate. On the control the dephasing is Z; on the
  target, in the Hadamard frame, it is X.
- **single-qubit gates:** depolarising.
- **data qubits at each round start:** dephasing (gate-period idling, storage, electron T1
  flips), bit flips, depolarising swap error, and a correlated Z Z on every neighbouring
  data pair (residual coupling crosstalk).
- **measurement and reset:** flip probabilities.

Decoding uses the circuit's own detector error model: an ideal, calibrated MWPM decoder.
"""

from __future__ import annotations

import itertools
import math
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np

from alphaqchip.qec.correlated import per_round
from alphaqchip.qec.pymatching_adapter import sample_logical_errors


@dataclass(frozen=True)
class NoiseParams:
    p2_depol: float  # two-qubit depolarising per CZ
    p2_dephase: float  # Z per qubit during a CZ (lab frame)
    p1: float  # single-qubit depolarising per gate
    data_z: float  # data dephasing per round (lab frame)
    data_x: float  # data bit flips per round (lab frame)
    data_depol: float  # depolarising per round (storage swaps)
    p_meas: float
    p_init: float
    p_zz: float = 0.0  # correlated Z Z per neighbouring data pair per round
    label: str = ""


def _neighbour_pairs(coords: dict[int, list[float]], qubits: list[int]) -> list[tuple[int, int]]:
    """Nearest-neighbour data pairs (by coordinates; a chain in index order without them)."""
    if len(qubits) < 2:
        return []
    if not all(q in coords for q in qubits):  # the repetition code has no coordinates
        qs = sorted(qubits)
        return list(itertools.pairwise(qs))
    pts = {q: np.array(coords[q][:2]) for q in qubits}
    dmin = min(float(np.linalg.norm(pts[a] - pts[b])) for i, a in enumerate(qubits)
               for b in qubits[i + 1:])
    return [(a, b) for i, a in enumerate(qubits) for b in qubits[i + 1:]
            if float(np.linalg.norm(pts[a] - pts[b])) <= dmin * 1.01]


def _rebuild(circ: Any, n: NoiseParams, hadamard_frame: bool, marker: bool = False) -> Any:
    """Insert the channels. ``hadamard_frame``: map lab-frame Z to X (repetition code).
    ``marker``: keep a DEPOLARIZE1(0) on the data qubits at each round start (a no-op that
    lets instruction-level simulators find the round boundaries)."""
    import stim

    coords = circ.get_final_qubit_coordinates()

    def zx(px: float, pz: float) -> tuple[float, float]:
        return (pz, px) if hadamard_frame else (px, pz)

    def build(block: Any) -> Any:
        out = stim.Circuit()
        for inst in block:
            if isinstance(inst, stim.CircuitRepeatBlock):
                out.append(stim.CircuitRepeatBlock(inst.repeat_count, build(inst.body_copy())))
                continue
            if inst.name == "DEPOLARIZE1" and inst.gate_args_copy()[0] < 1e-6:  # round marker
                data = [t.value for t in inst.targets_copy()]
                if marker:
                    out.append("DEPOLARIZE1", data, 0.0)
                px, pz = zx(n.data_x, n.data_z)
                if px > 0:
                    out.append("X_ERROR", data, px)  # independent X and Z (Y = both, 2nd order)
                if pz > 0:
                    out.append("Z_ERROR", data, pz)
                if n.data_depol > 0:
                    out.append("DEPOLARIZE1", data, n.data_depol)
                if n.p_zz > 0:
                    for a, b in _neighbour_pairs(coords, data):
                        tg = (stim.target_x if hadamard_frame else stim.target_z)
                        out.append("CORRELATED_ERROR", [tg(a), tg(b)], n.p_zz)
                continue
            out.append(inst)
            if inst.name == "CX":
                t = inst.targets_copy()
                for c, tq in zip(t[::2], t[1::2], strict=True):
                    pairs = [c.value, tq.value]
                    if n.p2_depol > 0:
                        out.append("DEPOLARIZE2", pairs, n.p2_depol)
                    # lab-frame dephasing: Z on the control, X on the Hadamard-framed target
                    if hadamard_frame:
                        out.append("X_ERROR", [c.value], n.p2_dephase)
                        out.append("Z_ERROR", [tq.value], n.p2_dephase)
                    else:
                        out.append("Z_ERROR", [c.value], n.p2_dephase)
                        out.append("X_ERROR", [tq.value], n.p2_dephase)
            elif inst.name in ("H", "S", "SQRT_X") and n.p1 > 0:
                out.append("DEPOLARIZE1", inst.targets_copy(), n.p1)
        return out

    return build(circ)


def surface_memory(d: int, rounds: int, n: NoiseParams, marker: bool = False) -> Any:
    import stim

    circ = stim.Circuit.generated("surface_code:rotated_memory_x", distance=d, rounds=rounds,
                                  after_clifford_depolarization=0.0,
                                  before_round_data_depolarization=1e-9,
                                  before_measure_flip_probability=n.p_meas,
                                  after_reset_flip_probability=n.p_init)
    return _rebuild(circ, n, hadamard_frame=False, marker=marker)


def repetition_memory(d: int, rounds: int, n: NoiseParams) -> Any:
    import stim

    circ = stim.Circuit.generated("repetition_code:memory", distance=d, rounds=rounds,
                                  after_clifford_depolarization=0.0,
                                  before_round_data_depolarization=1e-9,
                                  before_measure_flip_probability=n.p_meas,
                                  after_reset_flip_probability=n.p_init)
    return _rebuild(circ, n, hadamard_frame=True)


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return 0.0, 1.0
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def memory_point(code: str, d: int, n: NoiseParams, rounds: int | None = None,
                 max_shots: int = 400_000, target_errors: int = 300, seed: int = 1
                 ) -> dict[str, Any]:
    rounds = rounds or d
    circ = surface_memory(d, rounds, n) if code == "surface" else repetition_memory(d, rounds, n)
    k, shots = sample_logical_errors(circ, max_shots=max_shots, target_errors=target_errors,
                                     seed=seed)
    lo, hi = wilson(k, shots)
    pr = per_round(k / shots, rounds)
    extra = d * n.data_x if code == "repetition" else 0.0  # unprotected bit flips
    return {"code": code, "d": d, "rounds": rounds, "errors": k, "shots": shots,
            "per_round": pr + extra, "per_round_matched": pr,
            "per_round_ci": [per_round(lo, rounds) + extra, per_round(hi, rounds) + extra],
            "unprotected_added": extra}


def scan(code: str, ds: tuple[int, ...], n: NoiseParams, **kw: Any) -> dict[str, Any]:
    pts = [memory_point(code, d, n, **kw) for d in ds]
    lams = []
    for a, b in itertools.pairwise(pts):
        if b["per_round"] > 0:
            lams.append(a["per_round"] / b["per_round"])
    return {"noise": asdict(n), "points": pts, "Lambda": lams}
