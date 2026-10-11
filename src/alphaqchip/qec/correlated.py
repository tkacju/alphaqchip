"""Surface-code memories with spatially correlated spin-flip errors (exact sampling).

**Why correlated.** In a dense dipolar array one spin flip dephases many neighbours at once.
The strict circuit model counts each of those dephasings as an independent idle error. Here
the flip events themselves are sampled, and every error they cause in the same round is
applied together. The machinery is stim.FlipSimulator with per-shot Pauli masks injected at
the start of each round, where the circuit model puts its idle noise.

**What is sampled each round:**
- every molecule (code qubits and a buffer of spectator molecules around the patch) jumps with
  the probabilities of its :class:`~alphaqchip.spin.flip_statistics.FlipStats`, by kick size
  and kind;
- a jump inside the encoding gives the molecule an X or Y; a leak returns it (ideal leakage
  reduction) in a random state;
- every other molecule gets a Z with the per-jump probability of the echo-refocused telegraph
  model;
- every partner jumps with its own statistics and dephases its own molecule and the others
  through the cross couplings;
- the rest of each molecule's own dephasing stays an independent Z channel.

**Decoding and comparison.** Decoding always uses the error model of the independent circuit
with the same marginals, as a decoder calibrated on single-qubit error rates would. The
*bias-tailored* (XZZX) code is simulated as the CSS circuit with X and Z exchanged on one
colour of data qubits.

**Limit.** Gates and measurements keep the independent circuit noise. Leakage is not tracked
beyond its ideal reduction each round.
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from typing import Any

import numpy as np

from alphaqchip.spin.flip_statistics import FlipStats, kick_error

GATE_1Q = ("H", "S", "SQRT_X", "SQRT_X_DAG", "S_DAG")
GATE_2Q = ("CX", "CZ", "CY", "SWAP")


@dataclass(frozen=True)
class MemoryChannels:
    """Circuit noise of one round (depolarising parameters and flip probabilities)."""

    depolarize1: float
    depolarize2: float
    idle: float
    measure: float
    reset: float
    split: tuple[float, float, float] = (1 / 3, 1 / 3, 1 / 3)  # (x, y, z) fractions of idle

    def scaled(self, s: float) -> MemoryChannels:
        return MemoryChannels(
            depolarize1=min(self.depolarize1 * s, 0.75),
            depolarize2=min(self.depolarize2 * s, 15 / 16),
            idle=min(self.idle * s, 0.75),
            measure=min(self.measure * s, 0.5),
            reset=min(self.reset * s, 0.5),
            split=self.split,
        )


def data_colour(coords: Sequence[float]) -> int:
    """Colour of a data qubit of Stim's rotated code (the Hadamard-conjugated half of XZZX)."""
    i, j = (coords[0] - 1) / 2, (coords[1] - 1) / 2
    return round(i + j) % 2


def build_memory(
    ch: MemoryChannels,
    d: int,
    basis: str,
    *,
    tailored: bool = False,
    idle_on_measure: bool = False,
    flatten: bool = False,
) -> Any:
    """Rotated surface-code memory with the cell noise: idle (Pauli split) on data qubits at
    each round start, depolarising after 1q and 2q gates, reset and measurement flips.
    ``tailored`` swaps the X and Z idle probabilities on one colour of data qubits (XZZX
    code under Z-biased noise); ``idle_on_measure`` puts the idle channel on measure qubits."""
    import stim

    circ = stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis}",
        distance=d,
        rounds=d,
        after_clifford_depolarization=0.0,
        before_round_data_depolarization=max(ch.idle, 1e-12),
        before_measure_flip_probability=ch.measure,
        after_reset_flip_probability=ch.reset,
    )
    if flatten:
        circ = circ.flattened()
    coords = circ.get_final_qubit_coordinates()
    measure = [q for q, c in coords.items() if int(c[0]) % 2 == 0]
    px, py, pz = (ch.idle * f for f in ch.split)

    def rebuild(block: Any) -> Any:
        out = stim.Circuit()
        for inst in block:
            if isinstance(inst, stim.CircuitRepeatBlock):
                out.append(stim.CircuitRepeatBlock(inst.repeat_count, rebuild(inst.body_copy())))
                continue
            if inst.name == "DEPOLARIZE1":  # the round-start idle on data qubits
                targets = [t.value for t in inst.targets_copy()]
                plain = [q for q in targets if not (tailored and data_colour(coords[q]))]
                swapped = [q for q in targets if tailored and data_colour(coords[q])]
                if plain:
                    out.append("PAULI_CHANNEL_1", plain, [px, py, pz])
                if swapped:
                    out.append("PAULI_CHANNEL_1", swapped, [pz, py, px])
                if idle_on_measure:
                    out.append("PAULI_CHANNEL_1", measure, [px, py, pz])
                continue
            out.append(inst)
            if inst.name in GATE_1Q and ch.depolarize1 > 0:
                out.append("DEPOLARIZE1", inst.targets_copy(), ch.depolarize1)
            elif inst.name in GATE_2Q and ch.depolarize2 > 0:
                out.append("DEPOLARIZE2", inst.targets_copy(), ch.depolarize2)
        return out

    return rebuild(circ)


def per_round(p_shot: float, rounds: int) -> float:
    """Logical error per round from the per-shot error of a ``rounds``-round memory."""
    if p_shot >= 0.5:
        return 0.5
    return 0.5 * (1.0 - (1.0 - 2.0 * p_shot) ** (1.0 / rounds))


@dataclass(frozen=True)
class FlipModel:
    """Who flips, how often, and what each flip does to the other molecules."""

    pitch_nm: float
    j_nn_hz: float  # coupling of nearest molecules (in-plane, field along the normal)
    t_round_s: float
    molecule: FlipStats
    residual_z: float  # the molecule's own dephasing that no jump causes, per round
    partner: FlipStats | None = None
    j_pe_hz: float = 0.0
    r_pe_nm: float = 0.0
    buffer_cells: int = 6

    def scaled(
        self, s: float
    ) -> tuple[list[tuple[float, int, str]], list[tuple[float, int]], float]:
        """(molecule categories, partner categories, residual Z) with probabilities x s."""
        mol = [(q * s, k, kind) for k, kind, q in self.molecule.categories]
        par = [] if self.partner is None else [(q * s, k) for k, _, q in self.partner.categories]
        return mol, par, self.residual_z * s


def _phys(c: Sequence[float]) -> tuple[int, int]:
    """Stim coordinates of the rotated code -> cell indices of the square lattice."""
    x, y = c[0], c[1]
    return round((x + y) / 2), round((y - x) / 2)


def sample_memory(
    ch: MemoryChannels,
    model: FlipModel,
    d: int,
    basis: str,
    *,
    mode: str,
    shots: int,
    seed: int,
    scale: float = 1.0,
    tailored: bool = False,
    idle_on_measure: bool = False,
    batch: int = 1024,
    leakage_reduction: bool = True,
) -> dict[str, Any]:
    """Logical errors of a memory with independent (``mode='independent'``) or correlated
    (``'correlated'``) flips; ``'check'`` runs the independent channel through the chunked
    simulation (it must agree with ``'independent'``).

    ``leakage_reduction``: True (default, as the strict screens) returns a leaked molecule in a
    random state after the round it leaked in (an ideal reduction step each round); False
    leaves it leaked for the rest of the memory, where it scrambles its qubit every round
    (fully depolarising): no leakage reduction at all."""
    import pymatching
    import stim

    ch_s = ch.scaled(scale)
    circ = build_memory(ch_s, d, basis, tailored=tailored, idle_on_measure=idle_on_measure)
    matching = pymatching.Matching.from_detector_error_model(
        circ.detector_error_model(decompose_errors=True)
    )
    out: dict[str, Any] = {
        "d": d,
        "basis": basis,
        "mode": mode,
        "scale": scale,
        "tailored": tailored,
        "shots": shots,
    }
    if mode == "independent":
        det, obs = circ.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
        errors = int(np.sum(np.any(matching.decode_batch(det) != obs, axis=1)))
        return {**out, "errors": errors, "p_round": per_round(errors / shots, d)}

    rng = np.random.default_rng(seed)
    mol_cats, par_cats, pz_res = model.scaled(scale)
    flat = build_memory(
        ch_s, d, basis, tailored=tailored, idle_on_measure=idle_on_measure, flatten=True
    )
    coords = flat.get_final_qubit_coordinates()
    data = [q for q, c in coords.items() if int(c[0]) % 2 == 1]
    meas = [q for q, c in coords.items() if int(c[0]) % 2 == 0]
    data_set = set(data)
    targets = data + (meas if idle_on_measure else [])
    pos = {q: _phys(coords[q]) for q in coords}
    used = set(pos.values())
    us, vs = [p[0] for p in used], [p[1] for p in used]
    sites = [pos[q] for q in data] + [pos[q] for q in meas]
    site_qubit = data + meas
    b = model.buffer_cells
    for u in range(min(us) - b, max(us) + b + 1):
        for v in range(min(vs) - b, max(vs) + b + 1):
            if (u, v) not in used:
                sites.append((u, v))
                site_qubit.append(-1)
    sp = np.array(sites, dtype=float)
    tp = np.array([pos[q] for q in targets], dtype=float)
    r = np.sqrt(((sp[:, None, :] - tp[None, :, :]) ** 2).sum(-1))  # cell units
    same = r < 1e-9
    rr = np.where(same, 1.0, r)
    x_mol = math.pi * abs(model.j_nn_hz) * model.t_round_s / rr**3
    kicks = {k for _, k, _ in mol_cats} | {k for _, k in par_cats} | {1}
    vkick = np.vectorize(kick_error)
    z_mol = {k: np.where(same, 0.0, vkick(x_mol, k)) for k in kicks}
    a, rpe = model.pitch_nm, model.r_pe_nm
    if model.partner is not None:
        d2 = (r * a) ** 2 + rpe**2
        jx = abs(model.j_pe_hz) * (rpe**3 / 2) * np.abs(1 - 3 * rpe**2 / d2) / d2**1.5
        x_own = math.pi * abs(model.j_pe_hz) * model.t_round_s
        z_par = {
            k: np.where(same, kick_error(x_own, k), vkick(math.pi * jx * model.t_round_s, k))
            for k in kicks
        }
    swap_xz = np.array(
        [tailored and q in data_set and data_colour(coords[q]) == 1 for q in targets]
    )
    src_is_data = np.array([q in data_set for q in site_qubit])
    src_is_meas = np.array([q in set(meas) for q in site_qubit])
    n_sites, n_t = len(sites), len(targets)

    chunks = [stim.Circuit()]
    for inst in flat:
        if inst.name == "PAULI_CHANNEL_1":
            if mode == "check":
                chunks[-1].append(inst)
                continue
            if inst.targets_copy()[0].value in data_set:
                chunks.append(stim.Circuit())  # a round starts: the events go before it
                plain = [q for q, sw in zip(targets, swap_xz, strict=True) if not sw]
                swapped = [q for q, sw in zip(targets, swap_xz, strict=True) if sw]
                if plain:
                    chunks[-1].append("PAULI_CHANNEL_1", plain, [0.0, 0.0, pz_res])
                if swapped:
                    chunks[-1].append("PAULI_CHANNEL_1", swapped, [pz_res, 0.0, 0.0])
            continue
        chunks[-1].append(inst)

    errors = done = 0
    n_q = flat.num_qubits
    t_index = np.array(targets)
    t_pos = {q: k for k, q in enumerate(targets)}
    z_rate = []
    leaked_fraction = []
    while done < shots:
        nb = min(batch, shots - done)
        sim = stim.FlipSimulator(batch_size=nb, num_qubits=n_q, seed=int(rng.integers(2**31)))
        leaked = np.zeros((nb, n_t), dtype=bool)
        for k, chunk in enumerate(chunks):
            if k > 0 and mode == "correlated":
                xc = np.zeros((nb, n_t), dtype=np.int64)
                zc = np.zeros((nb, n_t), dtype=np.int64)
                if not leakage_reduction and leaked.any():  # leaked: scrambled every round
                    xc += (leaked & (rng.random((nb, n_t)) < 0.5)).astype(np.int64)
                    zc += (leaked & (rng.random((nb, n_t)) < 0.5)).astype(np.int64)
                for q, kick, kind in mol_cats:
                    s_idx, b_idx = np.nonzero(rng.random((n_sites, nb)) < q)
                    if not s_idx.size:
                        continue
                    hit = rng.random((s_idx.size, n_t)) < z_mol[kick][s_idx]
                    np.add.at(zc, b_idx, hit.astype(np.int64))
                    own = src_is_data[s_idx] | (src_is_meas[s_idx] & idle_on_measure)
                    for s, bb in zip(s_idx[own], b_idx[own], strict=True):
                        col = t_pos[site_qubit[s]]
                        if kind == "flip":  # X or Y on the flipped molecule
                            xc[bb, col] += 1
                            zc[bb, col] += rng.random() < 0.5
                        elif leakage_reduction:  # leaked, returned in a random state
                            xc[bb, col] += rng.random() < 0.5
                            zc[bb, col] += rng.random() < 0.5
                        else:  # leaked for good
                            leaked[bb, col] = True
                for q, kick in par_cats:
                    s_idx, b_idx = np.nonzero(rng.random((n_sites, nb)) < q)
                    if s_idx.size:
                        hit = rng.random((s_idx.size, n_t)) < z_par[kick][s_idx]
                        np.add.at(zc, b_idx, hit.astype(np.int64))
                xb, zb = (xc.T % 2) == 1, (zc.T % 2) == 1
                z_rate.append(float(np.mean(zb[: len(data), :])))
                xb[swap_xz], zb[swap_xz] = zb[swap_xz], xb[swap_xz].copy()
                xm = np.zeros((n_q, nb), dtype=bool)
                zm = np.zeros((n_q, nb), dtype=bool)
                xm[t_index, :] = xb
                zm[t_index, :] = zb
                if xm.any():
                    sim.broadcast_pauli_errors(pauli="X", mask=xm)
                if zm.any():
                    sim.broadcast_pauli_errors(pauli="Z", mask=zm)
            if len(chunk):
                sim.do(chunk)
        det = sim.get_detector_flips().T
        obs = sim.get_observable_flips().T
        errors += int(np.sum(np.any(matching.decode_batch(det) != obs, axis=1)))
        leaked_fraction.append(float(np.mean(leaked[:, : len(data)])))
        done += nb
    return {
        **out,
        "errors": errors,
        "p_round": per_round(errors / shots, d),
        "z_from_events": float(np.mean(z_rate)) if z_rate else None,
        "leaked_data_fraction_at_end": float(np.mean(leaked_fraction)) if leaked_fraction else 0.0,
        "leakage_reduction": leakage_reduction,
    }


def _job(args: tuple[Any, ...]) -> dict[str, Any]:
    ch, model, d, basis, kwargs = args
    return sample_memory(ch, model, d, basis, **kwargs)


def fit_lambda(
    rows: Sequence[dict[str, Any]], targets: Sequence[float] = (1e-6, 1e-9)
) -> dict[str, Any]:
    """Weighted fit log p_L = a - (d+1)/2 log Lambda; the code size for each target logical
    error per round (cells = 2 d^2 - 1, one cell per qubit)."""
    ds = np.array([r["d"] for r in rows], dtype=float)
    pl = np.array([r["p_round"] for r in rows])
    w = np.array([max(r["errors"], 1) for r in rows], dtype=float)
    ok = (pl > 0) & (pl < 0.5)
    if ok.sum() < 2:
        return {"lambda": None}
    x = (ds[ok] + 1.0) / 2.0
    a_mat = np.vstack([np.ones_like(x), x]).T * np.sqrt(w[ok])[:, None]
    coef, *_ = np.linalg.lstsq(a_mat, np.log(pl[ok]) * np.sqrt(w[ok]), rcond=None)
    lam = math.exp(-coef[1])
    out: dict[str, Any] = {"lambda": lam, "intercept": math.exp(coef[0]), "targets": {}}
    if lam > 1.0:
        for target in targets:
            half = (coef[0] - math.log(target)) / math.log(lam)
            d = max(3, 2 * math.ceil(half) - 1)
            out["targets"][f"{target:g}"] = {"d": d, "cells": 2 * d * d - 1}
    return out


def operating_point(
    ch: MemoryChannels,
    model: FlipModel,
    *,
    distances: Sequence[int] = (3, 5, 7),
    codes: Sequence[str] = ("css", "xzzx"),
    bases: Sequence[str] = ("x", "z"),
    shots: dict[int, int] | None = None,
    mode: str = "correlated",
    workers: int = 1,
    seed: int = 71,
) -> dict[str, Any]:
    """Lambda and code size at the design's own noise (scale 1) for each code, in the worse
    memory basis."""
    shots = shots or {3: 60_000, 5: 40_000, 7: 25_000, 9: 15_000}
    jobs = [
        (
            ch,
            model,
            d,
            basis,
            {"mode": mode, "shots": shots[d], "seed": seed + d, "tailored": code == "xzzx"},
        )
        for code, basis, d in itertools.product(codes, bases, distances)
    ]
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(_job, jobs))
    else:
        rows = [_job(j) for j in jobs]
    out: dict[str, Any] = {"mode": mode, "codes": {}}
    for code in codes:
        per_basis = {}
        for basis in bases:
            sub = [r for r in rows if r["basis"] == basis and r["tailored"] == (code == "xzzx")]
            per_basis[basis] = {
                "p_round": {r["d"]: r["p_round"] for r in sub},
                "errors": {r["d"]: r["errors"] for r in sub},
                **fit_lambda(sub),
            }
        lams = [v["lambda"] for v in per_basis.values()]
        worst = None if any(x is None for x in lams) else min(float(x) for x in lams)
        out["codes"][code] = {"bases": per_basis, "lambda": worst}
    return out
