"""Leakage-aware surface-code memory without ideal leakage removal (Phase II no-go audit, item 5).

**Why.** PR #13's Stim memories tracked no leakage. They counted the S = 3/2 satellite leakage
of the CZ as depolarising error. PR #10-#12 removed leaked molecules ideally every round.
Neither holds without a demonstrated leakage-reduction unit (LRU). A leaked molecule stays out
of the qubit subspace until it relaxes back (seepage, about T1), and while leaked it scrambles
every check it takes part in.

**Model.** Stim's FlipSimulator, run instruction by instruction on the flattened circuit, with
a per-shot boolean ``leaked`` state per qubit:
- after each two-qubit gate, a qubit leaks with probability p_leak;
- a gate with a leaked partner applies a uniformly random Pauli to the other qubit;
- a leaked qubit is measured with a random outcome;
- at each round start, a leaked qubit returns (in a random state) with probability
  p_seep + p_lru, where p_lru is the removal efficiency of an LRU, if one exists;
- ``stationary_start``: the memory starts from the stationary leaked fraction
  f = r_in / (r_in + r_out) per qubit, since short d-round memories hide accumulation.

Decoding uses the leakage-free detector error model: a decoder that does not know about
leakage, as in the earlier PRs.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from alphaqchip.arch.qec_sim import NoiseParams, surface_memory
from alphaqchip.qec.correlated import per_round


@dataclass(frozen=True)
class LeakageParams:
    p_leak_2q: float  # per qubit per two-qubit gate
    p_seep: float  # per round, return to the computational subspace (relaxation)
    p_lru: float = 0.0  # per round, removal by an LRU (0: none, 1: ideal)
    stationary_start: bool = True
    reset_clears: bool = False  # resets return leaked qubits (optical NV/SiC reset: True)
    p_leak_round: float = 0.0  # per qubit per round, leakage created outside the CZs (e.g. by
    # a leakage-repair operation acting on a non-leaked qubit); Phase III


def leaky_memory(n: NoiseParams, lk: LeakageParams, d: int, rounds: int, shots: int,
                 seed: int = 1, batch: int = 2048) -> dict[str, Any]:
    import pymatching
    import stim

    circ = surface_memory(d, rounds, n, marker=True)
    matching = pymatching.Matching.from_detector_error_model(
        circ.detector_error_model(decompose_errors=True))
    flat = circ.flattened()
    nq = flat.num_qubits
    rng = np.random.default_rng(seed)
    errors = done = 0
    leaked_fraction = []
    # stationary leaked fraction per qubit: in-rate ~ (2q gates per round) p_leak
    gates_per_round = 4.0
    r_in = gates_per_round * lk.p_leak_2q + lk.p_leak_round
    r_out = lk.p_seep + lk.p_lru
    f_stat = r_in / (r_in + r_out) if (r_in + r_out) > 0 else 0.0
    while done < shots:
        b = min(batch, shots - done)
        sim = stim.FlipSimulator(batch_size=b, num_qubits=nq, seed=int(rng.integers(2**31)))
        leaked = np.zeros((nq, b), dtype=bool)
        if lk.stationary_start and f_stat > 0:
            leaked = rng.random((nq, b)) < f_stat
        for inst in flat:
            name = inst.name
            if name in ("M", "MR", "MX", "MRX"):
                flip = leaked & (rng.random((nq, b)) < 0.5)
                pauli = "Z" if name in ("MX", "MRX") else "X"
                if flip.any():
                    sim.broadcast_pauli_errors(pauli=pauli, mask=flip)
                sim.do(stim.CircuitInstruction(name, inst.targets_copy(), inst.gate_args_copy()))
                if lk.reset_clears and name in ("MR", "MRX"):
                    for t in inst.targets_copy():
                        leaked[t.value] = False
                continue
            if name == "DEPOLARIZE1" and inst.gate_args_copy()[0] == 0.0:
                # round start: return of leaked qubits (seepage or LRU), in a random state
                back = leaked & (rng.random((nq, b)) < r_out)
                if back.any():
                    for p in ("X", "Z"):
                        sim.broadcast_pauli_errors(pauli=p, mask=back & (rng.random((nq, b))
                                                                         < 0.5))
                    leaked &= ~back
                if lk.p_leak_round > 0:
                    leaked |= rng.random((nq, b)) < lk.p_leak_round
                leaked_fraction.append(float(leaked.mean()))
                sim.do(stim.CircuitInstruction(name, inst.targets_copy(), inst.gate_args_copy()))
                continue
            sim.do(stim.CircuitInstruction(name, inst.targets_copy(), inst.gate_args_copy()))
            if lk.reset_clears and name in ("R", "RX"):
                for t in inst.targets_copy():
                    leaked[t.value] = False
            if name in ("CX", "CZ"):
                t = [x.value for x in inst.targets_copy()]
                for a, c in zip(t[::2], t[1::2], strict=True):
                    for src, dst in ((a, c), (c, a)):
                        hit = leaked[src]
                        if hit.any():
                            for p in ("X", "Z"):
                                m = np.zeros((nq, b), dtype=bool)
                                m[dst] = hit & (rng.random(b) < 0.5)
                                if m.any():
                                    sim.broadcast_pauli_errors(pauli=p, mask=m)
                    new = rng.random((2, b)) < lk.p_leak_2q
                    leaked[a] |= new[0]
                    leaked[c] |= new[1]
        det = sim.get_detector_flips().T
        obs = sim.get_observable_flips().T
        pred = matching.decode_batch(det)
        errors += int(np.sum(np.any(pred != obs, axis=1)))
        done += b
    p_shot = errors / shots
    return {"d": d, "rounds": rounds, "shots": shots, "errors": errors,
            "per_round": per_round(p_shot, rounds), "stationary_leaked_fraction": f_stat,
            "mean_leaked_fraction": float(np.mean(leaked_fraction)) if leaked_fraction else 0.0}
