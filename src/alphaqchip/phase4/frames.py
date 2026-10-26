"""An independent Pauli-frame simulator of the rotated surface-code memory with leakage and
periodic repair (Phase IV, Task 5).

Nothing here is taken from Stim or from `alphaqchip.arch.qec_sim`.
- **Own layout and schedule.** Data at (r, c), r, c < d. Plaquettes with corners (r, c),
  (r, c+1), (r+1, c), (r+1, c+1) are X-type when r + c is even. Weight-2 X plaquettes sit on
  the top and bottom edges, weight-2 Z plaquettes on the left and right edges. The logical X
  is a column, the logical Z a row. The CNOT order (X: NW, NE, SW, SE; Z: NW, SW, NE, SE)
  makes the Z hooks vertical, perpendicular to the logical Z.
- **Own Pauli-frame propagation** in numpy: boolean X and Z frames per qubit and shot. CX
  maps X_c -> X_c X_t and Z_t -> Z_c Z_t; H swaps the frames; a measurement reads the X
  frame.
- **Own decoder graph** for the X-type detectors. Every single fault (with its probability)
  is injected and propagated through the same frame simulator; identical symptoms are merged.
  The graph is decoded with minimum-weight matching (pymatching on this independently built
  check matrix).

**Noise:** the physical channels are the same as the Phase II/III island model, so the two
implementations can be compared under common assumptions:
- data X / Z / depolarising and neighbouring ZZ at each round start;
- after every CX: two-qubit depolarising, Z on the control and X on the target;
- depolarising after each ancilla H;
- reset and measurement flips;
- leakage per CX, a leaked partner applying a random Pauli, random outcomes when leaked,
  seepage;
- the periodic repair from the exact transfer tables.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt

from alphaqchip.arch.qec_sim import NoiseParams
from alphaqchip.qec.correlated import per_round

BoolArray = npt.NDArray[np.bool_]
FaultLoc = tuple[str, int, int]
Fault = tuple[FaultLoc, list[tuple[int, str]]]
OUTCOMES = ("ok|ref", "ok|flagged", "ok|other", "leaked|ref", "leaked|flagged",
            "leaked|other")


@dataclass
class Layout:
    d: int
    n_data: int
    anc_type: list[str]  # "X" or "Z" per ancilla
    anc_data: list[list[int | None]]  # data per ancilla in schedule order (None: absent)
    logical_x: list[int]
    neighbours: list[tuple[int, int]]

    @property
    def n(self) -> int:
        return self.n_data + len(self.anc_type)

    def anc_index(self, k: int) -> int:
        return self.n_data + k


def build_layout(d: int) -> Layout:
    def q(r: int, c: int) -> int | None:
        return r * d + c if 0 <= r < d and 0 <= c < d else None

    anc_type: list[str] = []
    anc_data: list[list[int | None]] = []
    for r in range(-1, d):
        for c in range(-1, d):
            typ = "X" if (r + c) % 2 == 0 else "Z"
            bulk = 0 <= r <= d - 2 and 0 <= c <= d - 2
            top_bottom = r in (-1, d - 1) and 0 <= c <= d - 2 and typ == "X"
            left_right = c in (-1, d - 1) and 0 <= r <= d - 2 and typ == "Z"
            if not (bulk or top_bottom or left_right):
                continue
            nw, ne, sw, se = q(r, c), q(r, c + 1), q(r + 1, c), q(r + 1, c + 1)
            order = [nw, ne, sw, se] if typ == "X" else [nw, sw, ne, se]
            anc_type.append(typ)
            anc_data.append(order)
    neigh = []
    for r in range(d):
        for c in range(d):
            if c + 1 < d:
                neigh.append((r * d + c, r * d + c + 1))
            if r + 1 < d:
                neigh.append((r * d + c, (r + 1) * d + c))
    return Layout(d, d * d, anc_type, anc_data, [r * d for r in range(d)], neigh)


@dataclass(frozen=True)
class FrameRepair:
    """Per-application repair of one molecule type (the same physical content as
    `alphaqchip.phase4.island_sampler.RepairSpec`, re-implemented independently)."""
    table: dict[str, dict[str, float]]
    eps_flagged: float = 0.0
    eps_other: float = 0.0
    depol: float = 0.0
    z_extra: float = 0.0
    repaired_random: bool = True


@dataclass(frozen=True)
class FrameModel:
    n: NoiseParams
    p_leak_cx: float = 0.0
    p_seep: float = 0.0
    every: int = 1
    pz_pass: float = 0.0
    px_pass: float = 0.0
    seep_pass: float = 0.0
    data_repair: FrameRepair | None = None
    anc_repair: FrameRepair | None = None
    burn_rounds: int = 0


class FrameSim:
    def __init__(self, d: int, rounds: int, model: FrameModel):
        self.lay = build_layout(d)
        self.rounds = rounds
        self.m = model
        self.x_anc = [k for k, t in enumerate(self.lay.anc_type) if t == "X"]
        self.layers: list[list[tuple[int, int]]] = []
        for step in range(4):
            pairs = []
            for k, t in enumerate(self.lay.anc_type):
                dq = self.lay.anc_data[k][step]
                if dq is None:
                    continue
                a = self.lay.anc_index(k)
                pairs.append((a, dq) if t == "X" else (dq, a))
            self.layers.append(pairs)

    # ------------------------------------------------------------------ one run
    def run(self, shots: int, rng: np.random.Generator,
            faults: list[Fault] | None = None) -> dict[str, Any]:
        """Simulate ``shots`` noisy shots, or (``faults`` given) one shot per listed single
        fault with all other noise off. Returns X-type detector flips and the logical flip."""
        lay, m, nq = self.lay, self.m, self.lay.n
        noisy = faults is None
        s = shots if faults is None else len(faults)
        fx = np.zeros((nq, s), dtype=bool)
        fz = np.zeros((nq, s), dtype=bool)
        leaked = np.zeros((nq, s), dtype=bool)
        phase = rng.integers(0, max(1, m.every), s) if noisy else np.zeros(s, dtype=int)
        is_data = np.zeros(nq, dtype=bool)
        is_data[:lay.n_data] = True
        if noisy and m.burn_rounds:
            for rr in range(-m.burn_rounds, 0):
                rep = ((rr + phase) % max(1, m.every)) == 0
                leaked = self._chain_round(rng, leaked, rep, is_data)
        fault_at: dict[FaultLoc, list[tuple[int, list[tuple[int, str]]]]] = {}
        if not noisy:
            assert faults is not None
            for shot, (loc, spec) in enumerate(faults):
                fault_at.setdefault(loc, []).append((shot, spec))

        def inject(loc: tuple[str, int, int]) -> None:
            for shot, spec in fault_at.get(loc, []):
                for q, pa in spec:
                    if pa in "XY":
                        fx[q, shot] ^= True
                    if pa in "ZY":
                        fz[q, shot] ^= True

        def rand(p: float) -> BoolArray:
            return rng.random((nq, s)) < p if noisy and p > 0 else np.zeros((nq, s), dtype=bool)

        data_sel = np.zeros((nq, 1), dtype=bool)
        data_sel[:lay.n_data] = True
        # data prepared in |+>: a Z flip with p_init
        if noisy:
            fz[:lay.n_data] ^= (rng.random((lay.n_data, s)) < m.n.p_init)
        inject(("prep", 0, 0))
        prev: npt.NDArray[np.bool_] | None = None
        dets = []
        for r in range(self.rounds):
            # ---- round start (marker)
            if noisy:
                rep = ((r + phase) % max(1, m.every)) == 0
                p_ret = m.p_seep + np.where(rep, m.seep_pass, 0.0)
                back = leaked & (rng.random((nq, s)) < p_ret[None, :])
                fx ^= back & (rng.random((nq, s)) < 0.5)
                fz ^= back & (rng.random((nq, s)) < 0.5)
                leaked &= ~back
                if m.data_repair is not None or m.anc_repair is not None:
                    leaked = self._repair(rng, leaked, fx, fz, rep, is_data)
                    dmask = data_sel & rep[None, :] & ~leaked
                    fz ^= dmask & (rng.random((nq, s)) < m.pz_pass)
                    fx ^= dmask & (rng.random((nq, s)) < m.px_pass)
                d_rows = slice(0, lay.n_data)
                fx[d_rows] ^= rng.random((lay.n_data, s)) < m.n.data_x
                fz[d_rows] ^= rng.random((lay.n_data, s)) < m.n.data_z
                self._depol1(rng, fx, fz, d_rows, m.n.data_depol, s)
                if m.n.p_zz > 0:
                    for a, b in lay.neighbours:
                        hit = rng.random(s) < m.n.p_zz
                        fz[a] ^= hit
                        fz[b] ^= hit
            inject(("data", r, 0))
            # ---- ancilla reset (+ H for X-type), noise as in the island circuit
            a_rows = slice(lay.n_data, nq)
            fx[a_rows] = False
            fz[a_rows] = False
            if noisy:
                fx[a_rows] ^= rng.random((nq - lay.n_data, s)) < m.n.p_init
            for k in self.x_anc:  # H: swap frames
                a = lay.anc_index(k)
                fx[a], fz[a] = fz[a].copy(), fx[a].copy()
            if noisy:
                for k in self.x_anc:
                    self._depol1(rng, fx, fz, slice(lay.anc_index(k), lay.anc_index(k) + 1),
                                 m.n.p1, s)
            inject(("anc_prep", r, 0))
            # ---- four CX layers
            for step, pairs in enumerate(self.layers):
                for c, t in pairs:
                    fx[t] ^= fx[c]
                    fz[c] ^= fz[t]
                    if noisy:
                        self._cx_noise(rng, fx, fz, leaked, c, t, s)
                inject(("cx", r, step))
            # ---- measurement (H on X-type, flips, read X frame)
            for k in self.x_anc:
                a = lay.anc_index(k)
                fx[a], fz[a] = fz[a].copy(), fx[a].copy()
            if noisy:
                for k in self.x_anc:
                    self._depol1(rng, fx, fz, slice(lay.anc_index(k), lay.anc_index(k) + 1),
                                 m.n.p1, s)
            inject(("anc_meas", r, 0))
            out = np.zeros((len(self.x_anc), s), dtype=bool)
            for j, k in enumerate(self.x_anc):
                a = lay.anc_index(k)
                o_ = fx[a].copy()
                if noisy:
                    o_ ^= rng.random(s) < m.n.p_meas
                    rnd = leaked[a] & (rng.random(s) < 0.5)
                    o_ = np.where(leaked[a], rnd, o_)
                out[j] = o_
            dets.append(out if prev is None else out ^ prev)
            prev = out
        # ---- final data measurement in X: read the Z frame
        fin = fz[:lay.n_data].copy()
        if noisy:
            fin ^= rng.random((lay.n_data, s)) < m.n.p_meas
            rnd = rng.random((lay.n_data, s)) < 0.5
            fin = np.where(leaked[:lay.n_data], rnd, fin)
        for loc_shot, spec in fault_at.get(("final", 0, 0), []):
            for q, pa in spec:
                if pa in "ZY":
                    fin[q, loc_shot] ^= True
        last = np.zeros((len(self.x_anc), s), dtype=bool)
        for j, k in enumerate(self.x_anc):
            par = np.zeros(s, dtype=bool)
            for dq in lay.anc_data[k]:
                if dq is not None:
                    par ^= fin[dq]
            last[j] = par
        assert prev is not None
        dets.append(last ^ prev)
        logical = np.zeros(s, dtype=bool)
        for dq in lay.logical_x:
            logical ^= fin[dq]
        return {"detectors": np.concatenate(dets, axis=0).T, "logical": logical}

    # ------------------------------------------------------------------ noise helpers
    @staticmethod
    def _depol1(rng: np.random.Generator, fx: BoolArray, fz: BoolArray, rows: slice, p: float,
                s: int) -> None:
        if p <= 0:
            return
        shape = fx[rows].shape
        hit = rng.random(shape) < p
        kind = rng.integers(0, 3, shape)
        fx[rows] ^= hit & (kind != 2)
        fz[rows] ^= hit & (kind != 0)

    def _cx_noise(self, rng: np.random.Generator, fx: BoolArray, fz: BoolArray,
                  leaked: BoolArray, c: int, t: int, s: int) -> None:
        m = self.m
        if m.n.p2_depol > 0:
            hit = rng.random(s) < m.n.p2_depol
            k = rng.integers(1, 16, s)  # 15 non-identity two-qubit Paulis
            pc, pt = k // 4, k % 4  # 0 I, 1 X, 2 Y, 3 Z
            fx[c] ^= hit & ((pc == 1) | (pc == 2))
            fz[c] ^= hit & ((pc == 2) | (pc == 3))
            fx[t] ^= hit & ((pt == 1) | (pt == 2))
            fz[t] ^= hit & ((pt == 2) | (pt == 3))
        fz[c] ^= rng.random(s) < m.n.p2_dephase
        fx[t] ^= rng.random(s) < m.n.p2_dephase
        if m.p_leak_cx > 0:
            for src, dst in ((c, t), (t, c)):
                hit = leaked[src]
                if hit.any():
                    fx[dst] ^= hit & (rng.random(s) < 0.5)
                    fz[dst] ^= hit & (rng.random(s) < 0.5)
            leaked[c] |= rng.random(s) < m.p_leak_cx
            leaked[t] |= rng.random(s) < m.p_leak_cx

    def _apply(self, rng: np.random.Generator, spec: FrameRepair, leaked: BoolArray,
               mask: BoolArray, fx: BoolArray | None, fz: BoolArray | None) -> BoolArray:
        u = rng.random(leaked.shape)
        flag = np.where(u < spec.eps_flagged, 1,
                        np.where(u < spec.eps_flagged + spec.eps_other, 2, 0))
        r = rng.random(leaked.shape)
        new = leaked.copy()
        for lk, tc in ((False, "comp"), (True, "leak")):
            for fi, fn in enumerate(("ref", "flagged", "other")):
                sel = mask & (leaked == lk) & (flag == fi)
                if not sel.any():
                    continue
                row = spec.table[f"{tc}|{fn}"]
                p_leaked_after = sum(row[o] for o in OUTCOMES if o.startswith("leaked")) / max(
                    1e-300, sum(row.values()))
                new[sel] = r[sel] < p_leaked_after
        if fx is not None and fz is not None:
            repaired = mask & leaked & ~new
            stayed = mask & ~leaked & ~new
            if spec.repaired_random:
                fx ^= repaired & (rng.random(leaked.shape) < 0.5)
                fz ^= repaired & (rng.random(leaked.shape) < 0.5)
            if spec.depol > 0:
                hit = stayed & (rng.random(leaked.shape) < spec.depol)
                kind = rng.integers(0, 3, leaked.shape)
                fx ^= hit & (kind != 2)
                fz ^= hit & (kind != 0)
            if spec.z_extra > 0:
                fz ^= stayed & (rng.random(leaked.shape) < spec.z_extra)
        return new

    def _repair(self, rng: np.random.Generator, leaked: BoolArray, fx: BoolArray, fz: BoolArray,
                rep: npt.NDArray[np.bool_], is_data: BoolArray) -> BoolArray:
        for spec, sel in ((self.m.data_repair, is_data), (self.m.anc_repair, ~is_data)):
            if spec is None:
                continue
            mask = sel[:, None] & rep[None, :]
            leaked = self._apply(rng, spec, leaked, mask, fx, fz)
        return leaked

    def _chain_round(self, rng: np.random.Generator, leaked: BoolArray,
                     rep: npt.NDArray[np.bool_], is_data: BoolArray) -> BoolArray:
        m = self.m
        nq, s = leaked.shape
        p_ret = m.p_seep + np.where(rep, m.seep_pass, 0.0)
        leaked = leaked & ~(rng.random((nq, s)) < p_ret[None, :])
        for spec, sel in ((m.data_repair, is_data), (m.anc_repair, ~is_data)):
            if spec is None:
                continue
            leaked = self._apply(rng, spec, leaked, sel[:, None] & rep[None, :], None, None)
        n_cx = np.zeros(nq)
        for pairs in self.layers:
            for c, t in pairs:
                n_cx[c] += 1
                n_cx[t] += 1
        p = 1 - (1 - m.p_leak_cx) ** n_cx
        return leaked | (rng.random((nq, s)) < p[:, None])

    # ------------------------------------------------------------------ decoder graph
    def fault_list(self) -> list[tuple[FaultLoc, list[tuple[int, str]], float]]:
        """Single faults that can flip X-type detectors (Z components), with probabilities."""
        lay, n = self.lay, self.m.n
        out: list[tuple[FaultLoc, list[tuple[int, str]], float]] = []
        for dq in range(lay.n_data):
            out.append((("prep", 0, 0), [(dq, "Z")], n.p_init))
            out.append((("final", 0, 0), [(dq, "Z")], n.p_meas))
        for r in range(self.rounds):
            for dq in range(lay.n_data):
                out.append((("data", r, 0), [(dq, "Z")], n.data_z + 2 * n.data_depol / 3))
            for a, b in lay.neighbours:
                if n.p_zz > 0:
                    out.append((("data", r, 0), [(a, "Z"), (b, "Z")], n.p_zz))
            for k in self.x_anc:
                a = lay.anc_index(k)
                out.append((("anc_prep", r, 0), [(a, "Z")], n.p_init + 2 * n.p1 / 3))
                out.append((("anc_meas", r, 0), [(a, "X")], n.p_meas + 2 * n.p1 / 3))
            for step, pairs in enumerate(self.layers):
                for c, t in pairs:
                    p4 = 4 * n.p2_depol / 15
                    out.append((("cx", r, step), [(c, "Z")], p4 + n.p2_dephase))
                    out.append((("cx", r, step), [(t, "Z")], p4))
                    out.append((("cx", r, step), [(c, "Z"), (t, "Z")], p4))
        return out

    def build_matching(self) -> Any:
        import pymatching
        import scipy.sparse as sp

        flist = self.fault_list()
        res = self.run(0, np.random.default_rng(0),
                       faults=[(loc, spec) for loc, spec, _ in flist])
        det, logi = res["detectors"], res["logical"]
        merged: dict[tuple[int, ...], list[float]] = {}
        dropped = 0
        for i, (_, _, p) in enumerate(flist):
            if p <= 0:
                continue
            key = tuple(np.flatnonzero(det[i]).tolist())
            if len(key) == 0:
                continue
            if len(key) > 2:
                dropped += 1
                continue
            obs = bool(logi[i])
            cur = merged.get(key)
            if cur is None:
                merged[key] = [p, 1.0 if obs else 0.0, p if obs else 0.0]
            else:
                p_old = cur[0]
                cur[0] = p_old + p - 2 * p_old * p
                cur[2] += p if obs else 0.0
        n_det = det.shape[1]
        rows, cols, w, fr, fc = [], [], [], [], []
        for j, (key, (p, _, p_obs)) in enumerate(merged.items()):
            for k in key:
                rows.append(k)
                cols.append(j)
            pp = min(max(p, 1e-12), 0.5 - 1e-9)
            w.append(np.log((1 - pp) / pp))
            if p_obs > 0.5 * p:  # majority observable effect for this symptom
                fr.append(0)
                fc.append(j)
        h = sp.csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                          shape=(n_det, len(merged)))
        lmat = sp.csc_matrix((np.ones(len(fr), dtype=np.uint8), (fr, fc)),
                             shape=(1, len(merged)))
        self.dropped_hyperedges = dropped
        return pymatching.Matching(h, weights=np.array(w), faults_matrix=lmat)

    def memory(self, shots: int, seed: int = 1, batch: int = 4096) -> dict[str, Any]:
        matching = self.build_matching()
        rng = np.random.default_rng(seed)
        errors = done = 0
        while done < shots:
            b = min(batch, shots - done)
            res = self.run(b, rng)
            pred = matching.decode_batch(res["detectors"].astype(np.uint8))
            errors += int(np.sum(pred[:, 0].astype(bool) != res["logical"]))
            done += b
        return {"d": self.lay.d, "rounds": self.rounds, "shots": shots, "errors": errors,
                "per_round": per_round(errors / shots, self.rounds),
                "dropped_hyperedges": self.dropped_hyperedges}


def lam_pairs(results: dict[int, dict[str, Any]]) -> dict[str, float]:
    out = {}
    for a, b in itertools.pairwise(sorted(results)):
        pa, pb = results[a]["per_round"], results[b]["per_round"]
        out[f"{a}->{b}"] = pa / pb if pb > 0 else float("inf")
    return out
