"""Island memory with periodic explicit leakage repair and per-molecule flag tracking
(Phase IV, Task 1).

**What Phase III's island did** (`scripts/phase3_island_lru.py`):
- the repair was averaged into every round: removal probability repair / k per round,
  induced leakage induced / k per round, extra depolarisation / k per round;
- the flag was assumed perfectly reset;
- the data qubit's dephasing during the ~10 us repair window was not charged (the random
  quasi-static phase was calibrated out per noise realisation).

**What this sampler does** (Stim FlipSimulator, instruction by instruction, as
`alphaqchip.phase2.leakage.leaky_memory`, whose physics it keeps for everything else):
- **Periodic repair.** Molecules are repaired only in rounds where
  (round + phase) mod k == 0, with a random phase per shot so that rounds are sampled
  uniformly over the period. The repair round is longer by ``t_pass``: extra storage noise
  and extra seepage are applied in that round only.
- **Explicit flag state per molecule and application.** Before each application the flag
  is drawn from its post-reset distribution: reference, flagged (residual) or other
  (inert). The joint outcome (target leaked or not, flag class after) is sampled from the
  exact few-body transfer table (`alphaqchip.phase4.flag_channel`).
- **Data vs ancilla molecules.**
  - Data molecules use a molecular flag (the partner ancilla). A repaired data molecule
    returns in a random computational state. A non-leaked one receives the operation's
    depolarisation plus the window dephasing ``z_extra``.
  - Ancilla molecules use their NV. The operation sits between the ancilla's measurement and
    its re-initialisation, so a repaired ancilla needs no Pauli error.
- **Burn-in.** The leakage chain (CZ leak-in, seepage, periodic repair) runs for
  ``burn_rounds`` before the memory starts, so the leaked fraction starts stationary for the
  periodic process.
- **Protocol B heralds.** If ``herald_error`` is set for data molecules, each application
  reads the flag with that assignment error. Each "flagged" outcome is passed to an optional
  erasure-aware decoder as a soft erasure: the edges of a Pauli error on that data qubit at
  that round get the posterior error probability.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.arch.qec_sim import NoiseParams, surface_memory
from alphaqchip.qec.correlated import per_round

BoolArray = npt.NDArray[np.bool_]
OUTCOMES = ("ok|ref", "ok|flagged", "ok|other", "leaked|ref", "leaked|flagged",
            "leaked|other")


@dataclass(frozen=True)
class RepairSpec:
    """Per-application repair of one molecule type."""
    # P(outcome | target class, flag class before): keys "comp|ref" ... "leak|other"
    table: dict[str, dict[str, float]]
    eps_flagged: float = 0.0  # P(flag starts flagged), a residual of the previous reset
    eps_other: float = 0.0  # P(flag starts inert: NV +1, NV0, a leaked molecular flag)
    depol: float = 0.0  # depolarisation of a non-leaked target per application
    z_extra: float = 0.0  # extra Z of a non-leaked target per application (window dephasing)
    spectator: float = 0.0  # depolarisation per application (parked-neighbour disturbance)
    repaired_random: bool = True  # a repaired target returns in a random state (data)
    herald_error: float | None = None  # Protocol B: flag assignment error (None: no readout)


@dataclass(frozen=True)
class RepairSchedule:
    every: int = 1
    t_pass: float = 0.0  # extra time of a repair round (s)
    t2n: float = 0.1
    t_exit: float = 0.227
    burn_rounds: int = 0
    data: RepairSpec | None = None
    ancilla: RepairSpec | None = None
    extra: dict[str, Any] = field(default_factory=dict)


def _cumulative(table: dict[str, dict[str, float]], key: str) -> npt.NDArray[np.float64]:
    row = table[key]
    p = np.array([max(0.0, row.get(o, 0.0)) for o in OUTCOMES])
    s = p.sum()
    p = p / s if s > 0 else np.array([1, 0, 0, 0, 0, 0], dtype=float)
    return np.cumsum(p)


def apply_repair(rng: np.random.Generator, spec: RepairSpec, leaked: BoolArray,
                 mask: BoolArray) -> dict[str, BoolArray]:
    """One application on the molecules selected by ``mask`` (shape like ``leaked``).
    Returns the new leaked array and boolean masks for the Pauli errors and heralds."""
    shape = leaked.shape
    u = rng.random(shape)
    flag0 = np.where(u < spec.eps_flagged, 1, np.where(u < spec.eps_flagged + spec.eps_other,
                                                      2, 0))
    names = {0: "ref", 1: "flagged", 2: "other"}
    out_idx = np.zeros(shape, dtype=np.int64)
    r = rng.random(shape)
    for lk, tc in ((False, "comp"), (True, "leak")):
        for fi, fname in names.items():
            sel = mask & (leaked == lk) & (flag0 == fi)
            if not sel.any():
                continue
            cum = _cumulative(spec.table, f"{tc}|{fname}")
            out_idx[sel] = np.searchsorted(cum, r[sel], side="right").clip(0, 5)
    new_leaked = np.where(mask, out_idx >= 3, leaked)
    flagged_after = mask & ((out_idx == 1) | (out_idx == 4))
    repaired = mask & leaked & ~new_leaked
    stayed = mask & ~leaked & ~new_leaked
    res: dict[str, BoolArray] = {"leaked": new_leaked, "repaired": repaired,
                                 "flagged_after": flagged_after}
    rx = np.zeros(shape, dtype=bool)
    rz = np.zeros(shape, dtype=bool)
    if spec.repaired_random:
        rx |= repaired & (rng.random(shape) < 0.5)
        rz |= repaired & (rng.random(shape) < 0.5)
    p_dep = spec.depol + spec.spectator
    if p_dep > 0:
        dep = stayed & (rng.random(shape) < p_dep)
        kind = rng.integers(0, 3, shape)
        rx |= dep & (kind != 2)
        rz |= dep & (kind != 0)
    if spec.z_extra > 0:
        rz ^= stayed & (rng.random(shape) < spec.z_extra)
    res["x"], res["z"] = rx, rz
    if spec.herald_error is not None:
        flip = rng.random(shape) < spec.herald_error
        res["herald"] = mask & (flagged_after ^ flip)
    return res


class ErasureDecoder:
    """Soft-erasure matching: per shot, the edges explained by an X or Z error on a heralded
    data qubit at the heralded round get the posterior error probability."""

    def __init__(self, circ: Any, data_qubits: list[int], n_markers: int):
        import pymatching
        import scipy.sparse as sp
        import stim

        from alphaqchip.qec.dem_matching import matching_from_dem

        self.pm = pymatching
        dem = circ.detector_error_model(decompose_errors=True)
        self.base = matching_from_dem(dem)
        edges = self.base.edges()
        nd = self.base.num_detectors
        rows: list[int] = []
        cols: list[int] = []
        fr: list[int] = []
        fc: list[int] = []
        self.p = np.zeros(len(edges))
        self.key: dict[tuple[int, int], int] = {}
        for j, (u, v, a) in enumerate(edges):
            rows.append(u)
            cols.append(j)
            if v is not None:
                rows.append(v)
                cols.append(j)
            self.p[j] = a["error_probability"]
            self.key[(min(u, -1 if v is None else v), max(u, -1 if v is None else v))] = j
            for f in a["fault_ids"]:
                fr.append(f)
                fc.append(j)
        self.h = sp.csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                               shape=(nd, len(edges)))
        self.lmat = sp.csc_matrix((np.ones(len(fr), dtype=np.uint8), (fr, fc)),
                                  shape=(circ.num_observables, len(edges)))
        # single-fault signatures: an X or Z on data qubit q right after marker r
        flat = circ.flattened()
        markers = [i for i, inst in enumerate(flat) if inst.name == "DEPOLARIZE1"
                   and inst.gate_args_copy()[0] == 0.0]
        self.sig: dict[tuple[int, int, str], list[int]] = {}
        jobs = [(q, r, p) for r in range(len(markers)) for q in data_qubits for p in "XZ"]
        nq = flat.num_qubits
        sim = stim.FlipSimulator(batch_size=len(jobs), num_qubits=nq,
                                 disable_stabilizer_randomization=True)
        clean = stim.Circuit()
        noise = {"DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR", "Y_ERROR", "Z_ERROR", "E",
                 "ELSE_CORRELATED_ERROR", "PAULI_CHANNEL_1", "PAULI_CHANNEL_2"}
        for inst in flat:  # noiseless copy that keeps the round markers
            if inst.name == "DEPOLARIZE1" and inst.gate_args_copy()[0] == 0.0:
                clean.append(inst)
            elif inst.name in noise:
                continue
            elif inst.name in ("M", "MR", "MX", "MRX", "R", "RX", "MY", "RY"):
                clean.append(stim.CircuitInstruction(inst.name, inst.targets_copy()))
            else:
                clean.append(inst)
        m_idx = 0
        for inst in clean:
            if inst.name == "DEPOLARIZE1" and inst.gate_args_copy()[0] == 0.0:
                for p in "XZ":
                    mask = np.zeros((nq, len(jobs)), dtype=bool)
                    for k, (q, r, pp) in enumerate(jobs):
                        if r == m_idx and pp == p:
                            mask[q, k] = True
                    if mask.any():
                        sim.broadcast_pauli_errors(pauli=p, mask=mask)
                m_idx += 1
                continue
            sim.do(inst)
        det = sim.get_detector_flips().T
        for k, (q, r, p) in enumerate(jobs):
            fl = [int(x) for x in np.flatnonzero(det[k])]
            ids: list[int] = []
            hit: int | None = None
            if len(fl) == 1:
                hit = self.key.get((-1, fl[0]))
            elif len(fl) == 2:
                hit = self.key.get((min(fl), max(fl)))
            if hit is not None:
                ids.append(hit)
            self.sig[(q, r, p)] = ids
        self.n_markers = len(markers)

    def decode(self, det: npt.NDArray[np.bool_],
               heralds: list[list[tuple[int, int, float]]]) -> npt.NDArray[np.bool_]:
        pred = self.base.decode_batch(det)
        for s, hs in enumerate(heralds):
            if not hs:
                continue
            p = self.p.copy()
            for q, r, post in hs:
                for pa in "XZ":
                    for j in self.sig.get((q, r, pa), []):
                        p[j] = max(p[j], 0.5 * post)
            p = np.clip(p, 1e-12, 0.5 - 1e-9)
            w = np.log((1 - p) / p)
            m = self.pm.Matching(self.h, weights=w, faults_matrix=self.lmat)
            pred[s] = m.decode(det[s])
        return pred


def periodic_memory(n: NoiseParams, p_leak_cz: float, p_seep: float, sched: RepairSchedule,
                    d: int, rounds: int, shots: int, seed: int = 1, batch: int = 2048,
                    erasure_decoding: bool = False, herald_posterior: float = 0.5
                    ) -> dict[str, Any]:
    """Leakage-aware memory (X basis) with periodic explicit repair. ``p_seep``: per-round
    return probability of a leaked molecule in a normal round."""
    import stim

    from alphaqchip.qec.dem_matching import matching_from_circuit

    circ = surface_memory(d, rounds, n, marker=True)
    matching = matching_from_circuit(circ)
    flat = circ.flattened()
    nq = flat.num_qubits
    data = sorted({t.value for inst in flat if inst.name == "DEPOLARIZE1"
                   and inst.gate_args_copy()[0] == 0.0 for t in inst.targets_copy()})
    anc = sorted({t.value for inst in flat if inst.name == "MR" for t in inst.targets_copy()})
    is_data = np.zeros(nq, dtype=bool)
    is_data[data] = True
    is_anc = np.zeros(nq, dtype=bool)
    is_anc[anc] = True
    used = is_data | is_anc
    n_cx = np.zeros(nq)
    for inst in flat:
        if inst.name in ("CX", "CZ"):
            for t in inst.targets_copy():
                n_cx[t.value] += 1
    p_leak_round_cz = 1 - (1 - p_leak_cz) ** (n_cx / max(1, rounds))  # chain leak-in per round
    k = max(1, sched.every)
    t_pass = sched.t_pass
    pz_pass = t_pass / sched.t2n / 2 + 0.5 * t_pass / sched.t_exit
    px_pass = 0.5 * t_pass / sched.t_exit
    seep_pass = t_pass / sched.t_exit
    dec = ErasureDecoder(circ, data, rounds) if erasure_decoding else None
    rng = np.random.default_rng(seed)
    errors = done = 0
    leak_hist: list[float] = []
    n_heralds = n_true = 0
    while done < shots:
        b = min(batch, shots - done)
        sim = stim.FlipSimulator(batch_size=b, num_qubits=nq, seed=int(rng.integers(2**31)))
        leaked = np.zeros((nq, b), dtype=bool)
        phase = rng.integers(0, k, b)
        # burn-in of the leakage chain (no Pauli frame), rounds -burn .. -1
        for rr in range(-sched.burn_rounds, 0):
            rep = ((rr + phase) % k) == 0
            leaked = _round_leak_chain(rng, leaked, p_leak_round_cz, p_seep, seep_pass, rep,
                                       sched, is_data, is_anc)
        heralds: list[list[tuple[int, int, float]]] = [[] for _ in range(b)]
        m_idx = 0
        for inst in flat:
            name = inst.name
            if name in ("M", "MR", "MX", "MRX"):
                flip = leaked & (rng.random((nq, b)) < 0.5)
                if flip.any():
                    sim.broadcast_pauli_errors(pauli="Z" if name in ("MX", "MRX") else "X",
                                               mask=flip)
                sim.do(stim.CircuitInstruction(name, inst.targets_copy(),
                                               inst.gate_args_copy()))
                continue
            if name == "DEPOLARIZE1" and inst.gate_args_copy()[0] == 0.0:
                rep = ((m_idx + phase) % k) == 0  # per shot
                # seepage: normal per-round rate, plus the pass time in repair rounds
                p_ret = p_seep + np.where(rep, seep_pass, 0.0)
                back = leaked & (rng.random((nq, b)) < p_ret[None, :])
                if back.any():
                    for p in ("X", "Z"):
                        sim.broadcast_pauli_errors(pauli=p, mask=back & (rng.random((nq, b))
                                                                         < 0.5))
                    leaked &= ~back
                if rep.any():
                    leaked, hz = _apply_round_repair(rng, sim, leaked, rep, sched, is_data,
                                                     is_anc, pz_pass, px_pass)
                    if hz is not None:
                        qs, ss = np.nonzero(hz)
                        n_heralds += len(qs)
                        for q, s in zip(qs, ss, strict=True):
                            heralds[s].append((int(q), m_idx, herald_posterior))
                leak_hist.append(float(leaked[used].mean()))
                sim.do(stim.CircuitInstruction(name, inst.targets_copy(),
                                               inst.gate_args_copy()))
                m_idx += 1
                continue
            sim.do(stim.CircuitInstruction(name, inst.targets_copy(), inst.gate_args_copy()))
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
                    new = rng.random((2, b)) < p_leak_cz
                    leaked[a] |= new[0]
                    leaked[c] |= new[1]
        det = sim.get_detector_flips().T
        obs = sim.get_observable_flips().T
        pred = dec.decode(det, heralds) if dec is not None else matching.decode_batch(det)
        errors += int(np.sum(np.any(pred != obs, axis=1)))
        done += b
    p_shot = errors / shots
    return {"d": d, "rounds": rounds, "shots": shots, "errors": errors,
            "per_round": per_round(p_shot, rounds),
            "mean_leaked_fraction": float(np.mean(leak_hist)) if leak_hist else 0.0,
            "heralds_per_shot": n_heralds / shots, "every": k, "t_pass_s": t_pass,
            "erasure_decoding": erasure_decoding, "true_heralds": n_true}


def _round_leak_chain(rng: np.random.Generator, leaked: BoolArray,
                      p_leak_round_cz: npt.NDArray[np.float64], p_seep: float,
                      seep_pass: float, rep: npt.NDArray[np.bool_], sched: RepairSchedule,
                      is_data: BoolArray, is_anc: BoolArray) -> BoolArray:
    """One round of the leakage chain only: seepage, repair (if scheduled), and CZ leak-in
    with each qubit's own number of two-qubit gates per round (unused indices: none)."""
    nq, b = leaked.shape
    p_ret = p_seep + np.where(rep, seep_pass, 0.0)
    leaked = leaked & ~(rng.random((nq, b)) < p_ret[None, :])
    for spec, sel in ((sched.data, is_data), (sched.ancilla, is_anc)):
        if spec is None:
            continue
        mask = sel[:, None] & rep[None, :]
        res = apply_repair(rng, spec, leaked, mask)
        leaked = res["leaked"]
    leaked = leaked | (rng.random((nq, b)) < p_leak_round_cz[:, None])
    return leaked


def _apply_round_repair(rng: np.random.Generator, sim: Any, leaked: BoolArray,
                        rep: npt.NDArray[np.bool_], sched: RepairSchedule,
                        is_data: BoolArray, is_anc: BoolArray, pz_pass: float,
                        px_pass: float) -> tuple[BoolArray, BoolArray | None]:
    nq, b = leaked.shape
    heralds = None
    x = np.zeros((nq, b), dtype=bool)
    z = np.zeros((nq, b), dtype=bool)
    for spec, sel in ((sched.data, is_data), (sched.ancilla, is_anc)):
        if spec is None:
            continue
        mask = sel[:, None] & rep[None, :]
        res = apply_repair(rng, spec, leaked, mask)
        leaked = res["leaked"]
        x |= res["x"]
        z |= res["z"]
        if "herald" in res and spec is sched.data:
            heralds = res["herald"]
    # storage noise of the data during the pass (repair rounds only)
    if pz_pass > 0 or px_pass > 0:
        dmask = is_data[:, None] & rep[None, :] & ~leaked
        z ^= dmask & (rng.random((nq, b)) < pz_pass)
        x ^= dmask & (rng.random((nq, b)) < px_pass)
    if x.any():
        sim.broadcast_pauli_errors(pauli="X", mask=x)
    if z.any():
        sim.broadcast_pauli_errors(pauli="Z", mask=z)
    return leaked, heralds


def ideal_table(repair: float, induced: float) -> dict[str, dict[str, float]]:
    """A table reproducing the Phase III operating point (perfect flags): repair
    probability for a leaked target, induced leakage for a non-leaked one; a residual flag
    inverts the operation (non-leaked -> leaked; leaked stays)."""
    z = dict.fromkeys(OUTCOMES, 0.0)
    return {
        "comp|ref": {**z, "ok|ref": 1 - induced, "leaked|ref": induced},
        "leak|ref": {**z, "ok|flagged": repair, "leaked|ref": 1 - repair},
        "comp|flagged": {**z, "leaked|flagged": 1.0},
        "leak|flagged": {**z, "leaked|ref": 1.0},
        "comp|other": {**z, "ok|other": 1.0},
        "leak|other": {**z, "leaked|other": 1.0},
    }


def stationary_check(spec: RepairSpec, p_in: float, n: int = 200_000, rounds: int = 2000,
                     seed: int = 3) -> float:
    """Leaked fraction of the per-molecule chain after many periodic applications (k = 1),
    for checking the chain against the analytic stationary value."""
    rng = np.random.default_rng(seed)
    leaked = np.zeros(n, dtype=bool)
    for _ in range(rounds):
        res = apply_repair(rng, spec, leaked[None, :], np.ones((1, n), dtype=bool))
        leaked = res["leaked"][0] | (rng.random(n) < p_in)
    return float(leaked.mean())

