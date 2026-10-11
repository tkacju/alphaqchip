"""Layer II of the deep simulation of R4: the logical qubit (Stim + PyMatching).

Imported by scripts/deep_simulation_r4.py (``python scripts/deep_simulation_r4.py qec``).

1. Distance scan: logical error per round at R4's corrected (bound) channels for
   d = 3..13 in both memory bases; suppression factor Lambda; the distance and cell count
   for 1e-6 and 1e-9 per round.
2. Threshold crossing vs distance pair (all channels scaled together), CSS and a
   bias-tailored (XZZX) code.
3. Correlated spin flips: one flip dephases many molecules at once. The events are
   sampled exactly (stim.FlipSimulator with per-shot Pauli masks) and decoded with the
   independent model's error model. Same marginals as the independent model.
4. Layer I's S = 3/2 corrections to the idle channel (relaxation statistics, leakage
   removed by an ideal leakage-reduction step and counted as depolarising).
"""

from __future__ import annotations

import argparse
import itertools
import math
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np

# ------------------------------------------------------------------ circuits
GATE_1Q = ("H", "S", "SQRT_X", "SQRT_X_DAG", "S_DAG")
GATE_2Q = ("CX", "CZ", "CY", "SWAP")


def scaled(ch: dict[str, float], s: float) -> dict[str, float]:
    return {
        "depolarize1": min(ch["depolarize1"] * s, 0.75),
        "depolarize2": min(ch["depolarize2"] * s, 15 / 16),
        "idle": min(ch["idle"] * s, 0.75),
        "measure": min(ch["measure"] * s, 0.5),
        "reset": min(ch["reset"] * s, 0.5),
        "split": ch["split"],
    }


def data_colour(coords: list[float]) -> int:
    i, j = (coords[0] - 1) / 2, (coords[1] - 1) / 2
    return round(i + j) % 2


def build(
    ch: dict[str, float],
    d: int,
    basis: str,
    tailored: bool = False,
    idle_on_measure: bool = False,
    flatten: bool = False,
) -> Any:
    """Rotated surface-code memory with the cell noise: idle (Pauli split) on data qubits
    at each round start, depolarising after 1q and 2q gates, reset flips, measurement flips.
    ``tailored`` swaps the X and Z idle probabilities on one colour of data qubits: the
    CSS circuit of the XZZX code under Z-biased noise. ``idle_on_measure`` puts the same
    idle channel on the measure qubits too (after their reset)."""
    import stim

    circ = stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis}",
        distance=d,
        rounds=d,
        after_clifford_depolarization=0.0,
        before_round_data_depolarization=max(ch["idle"], 1e-12),
        before_measure_flip_probability=ch["measure"],
        after_reset_flip_probability=ch["reset"],
    )
    if flatten:
        circ = circ.flattened()
    coords = circ.get_final_qubit_coordinates()
    measure = [q for q, c in coords.items() if int(c[0]) % 2 == 0]
    px, py, pz = (ch["idle"] * f for f in ch["split"])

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
            if inst.name in GATE_1Q and ch["depolarize1"] > 0:
                out.append("DEPOLARIZE1", inst.targets_copy(), ch["depolarize1"])
            elif inst.name in GATE_2Q and ch["depolarize2"] > 0:
                out.append("DEPOLARIZE2", inst.targets_copy(), ch["depolarize2"])
        return out

    return rebuild(circ)


def per_round(p_shot: float, rounds: int) -> float:
    if p_shot >= 0.5:
        return 0.5
    return 0.5 * (1.0 - (1.0 - 2.0 * p_shot) ** (1.0 / rounds))


def sample_job(args: tuple[Any, ...]) -> dict[str, Any]:
    """Logical error per round of one circuit (independent noise)."""
    import pymatching

    ch, d, basis, tailored, target, max_shots, seed = args
    circ = build(ch, d, basis, tailored)
    sampler = circ.compile_detector_sampler(seed=seed)
    matching = pymatching.Matching.from_detector_error_model(
        circ.detector_error_model(decompose_errors=True)
    )
    errors = shots = 0
    batch = 1024
    while errors < target and shots < max_shots:
        det, obs = sampler.sample(batch, separate_observables=True)
        pred = matching.decode_batch(det)
        errors += int(np.sum(np.any(pred != obs, axis=1)))
        shots += batch
        batch = min(batch * 2, 32768)
    p_shot = errors / shots
    sigma = math.sqrt(max(p_shot * (1 - p_shot), 1e-300) / shots)
    return {
        "d": d,
        "basis": basis,
        "tailored": tailored,
        "errors": errors,
        "shots": shots,
        "p_shot": p_shot,
        "p_round": per_round(p_shot, d),
        "p_round_lo": per_round(max(p_shot - sigma, 0.0), d),
        "p_round_hi": per_round(p_shot + sigma, d),
    }


# ------------------------------------------------------------ 1. distance scan
def fit_lambda(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Least-squares fit log p_L = a - (d+1)/2 log Lambda over the rows (per round)."""
    ds = np.array([r["d"] for r in rows], dtype=float)
    pl = np.array([r["p_round"] for r in rows])
    ok = pl > 0
    if ok.sum() < 2:
        return {"Lambda": None}
    x = (ds[ok] + 1.0) / 2.0
    y = np.log(pl[ok])
    w = np.array([r["errors"] for r in rows])[ok].astype(float)
    a_mat = np.vstack([np.ones_like(x), x]).T * np.sqrt(w)[:, None]
    coef, *_ = np.linalg.lstsq(a_mat, y * np.sqrt(w), rcond=None)
    lam = math.exp(-coef[1])
    out: dict[str, Any] = {"Lambda": lam, "intercept": math.exp(coef[0])}
    if lam > 1.0:
        for target in (1e-6, 1e-9, 1e-12):
            half = (coef[0] - math.log(target)) / math.log(lam)  # (d+1)/2
            d = max(3, 2 * math.ceil(half) - 1)
            out[f"d_for_{target:g}"] = d
            out[f"cells_for_{target:g}"] = 2 * d * d - 1
    return out


def distance_scan(
    ch: dict[str, float], pool: ProcessPoolExecutor, tailored: bool, dists: tuple[int, ...]
) -> dict[str, Any]:
    jobs = [(ch, d, b, tailored, 400, 2_000_000, 1000 + d) for b in ("x", "z") for d in dists]
    rows = list(pool.map(sample_job, jobs))
    out: dict[str, Any] = {"rows": rows}
    for b in ("x", "z"):
        sub = [r for r in rows if r["basis"] == b]
        out[f"fit_{b}"] = fit_lambda(sub)
        out[f"Lambda_pairs_{b}"] = [
            {
                "d": f"{r0['d']}/{r1['d']}",
                "Lambda": r0["p_round"] / r1["p_round"] if r1["p_round"] else None,
            }
            for r0, r1 in itertools.pairwise(sub)
        ]
    return out


# ----------------------------------------------------- 2. crossing vs distance pair
def crossings(
    ch: dict[str, float],
    pool: ProcessPoolExecutor,
    basis: str,
    tailored: bool,
    scales: list[float],
    dists: tuple[int, ...],
) -> dict[str, Any]:
    jobs = [
        (scaled(ch, s), d, basis, tailored, 300, 400_000, 7 + d + int(100 * s))
        for s in scales
        for d in dists
    ]
    res = list(pool.map(sample_job, jobs))
    table = dict(zip([(s, d) for s in scales for d in dists], res, strict=True))
    pairs = []
    for d0, d1 in itertools.pairwise(dists):
        cross = None
        for s0, s1 in itertools.pairwise(scales):
            a0, b0 = table[(s0, d0)]["p_round"], table[(s0, d1)]["p_round"]
            a1, b1 = table[(s1, d0)]["p_round"], table[(s1, d1)]["p_round"]
            if min(a0, b0, a1, b1) <= 0:
                continue
            r0, r1 = math.log(b0 / a0), math.log(b1 / a1)
            if r0 < 0 <= r1:
                t = -r0 / (r1 - r0)
                cross = math.exp(math.log(s0) + t * (math.log(s1) - math.log(s0)))
                break
        pairs.append({"pair": f"{d0}/{d1}", "crossing_scale": cross})
    return {
        "basis": basis,
        "tailored": tailored,
        "scan": [
            {
                "scale": s,
                "d": d,
                "p_round": table[(s, d)]["p_round"],
                "errors": table[(s, d)]["errors"],
            }
            for s in scales
            for d in dists
        ],
        "pairs": pairs,
    }


# ------------------------------------------------------- 3. correlated spin flips
def _phys(c: list[float]) -> tuple[int, int]:
    x, y = c[0], c[1]
    return round((x + y) / 2), round((y - x) / 2)


def _z(x: np.ndarray) -> np.ndarray:
    out = np.zeros_like(x)
    nz = x > 0
    out[nz] = 0.5 * (1.0 - np.sin(x[nz]) / x[nz])
    return out


def correlated_job(args: tuple[Any, ...]) -> dict[str, Any]:
    """Correlated spin-flip noise (exact events) vs the independent model, same marginals.

    Variants: 'data' - idle noise on data qubits only (the pipeline's model);
    'all' - also on measure qubits. Mode 'independent' samples the independent channel;
    'correlated' replaces it by flip events: each molecule (code qubits and a 6-cell
    buffer of spectator molecules) flips with q per round (X or Y on itself) and gives
    every other molecule a Z with the per-flip probability of the lattice model; each
    partner flips with q_p and gives its own molecule Z with 1/2 and the others Z with
    the cross-coupling model. Residual independent dephasing keeps the rest of T2.
    Decoding always uses the independent model's error model of the same variant."""
    import pymatching
    import stim

    (ch, prm, d, basis, variant, mode, shots, seed, scale, *rest) = args
    stats: dict[str, float] | None = rest[0] if rest else None
    tailored: bool = bool(rest[1]) if len(rest) > 1 else False
    on_measure = variant == "all"
    ch_s = scaled(ch, scale)
    circ_rep = build(ch_s, d, basis, tailored=tailored, idle_on_measure=on_measure)
    matching = pymatching.Matching.from_detector_error_model(
        circ_rep.detector_error_model(decompose_errors=True)
    )
    rng = np.random.default_rng(seed)
    if mode == "independent":
        sampler = circ_rep.compile_detector_sampler(seed=seed)
        det, obs = sampler.sample(shots, separate_observables=True)
        pred = matching.decode_batch(det)
        errors = int(np.sum(np.any(pred != obs, axis=1)))
        return {
            "d": d,
            "basis": basis,
            "variant": variant,
            "mode": mode,
            "scale": scale,
            "errors": errors,
            "shots": shots,
            "p_round": per_round(errors / shots, d),
        }

    # correlated: same circuit, the round-start idle replaced by a residual + events.
    # Event categories (probability per molecule per round, field kick |dm|, own effect):
    # spin-1/2 statistics (the strict model) or the S = 3/2 Lindblad statistics.
    t, t1, t1p = prm["t_round"], prm["T1_e"], prm["T1_p"]
    if stats is None:
        cats = [(-math.expm1(-t / (2 * t1)) * scale, 1, "flip")]
        q_p = -math.expm1(-t / (2 * t1p)) * scale
        rate_phi = max(1.0 / prm["T2_intr"] - 1.0 / (2 * t1), 0.0)
        pz_res = -0.5 * math.expm1(-t * rate_phi) * scale
    else:
        cats = [
            (stats[f"q_{k}_{kind}"] * scale, k, kind) for k in (1, 2) for kind in ("flip", "leak")
        ]
        q_p = stats["q_partner"] * scale
        pz_res = stats["pz_own"] * scale
    flat = build(ch_s, d, basis, tailored=tailored, idle_on_measure=on_measure, flatten=True)
    coords = flat.get_final_qubit_coordinates()
    data = [qb for qb, c in coords.items() if int(c[0]) % 2 == 1]
    meas = [qb for qb, c in coords.items() if int(c[0]) % 2 == 0]
    targets = data + (meas if on_measure else [])
    pos = {qb: _phys(coords[qb]) for qb in coords}
    used = set(pos.values())
    us = [p[0] for p in used]
    vs = [p[1] for p in used]
    sites = [pos[qb] for qb in data] + [pos[qb] for qb in meas]
    site_qubit = data + meas
    for u in range(min(us) - 6, max(us) + 7):
        for v in range(min(vs) - 6, max(vs) + 7):
            if (u, v) not in used:
                sites.append((u, v))
                site_qubit.append(-1)
    sp = np.array(sites, dtype=float)
    tp = np.array([pos[qb] for qb in targets], dtype=float)
    r = np.sqrt(((sp[:, None, :] - tp[None, :, :]) ** 2).sum(-1))  # pitch units
    same = r < 1e-9
    rr = np.where(same, 1.0, r)
    z_mol = {k: np.where(same, 0.0, _z(k * math.pi * prm["J_c"] * t / rr**3)) for k in (1, 2)}
    # tailored code: colour-1 data qubits are Hadamard-conjugated (their X and Z swap)
    swap_xz = np.array(
        [tailored and qb in set(data) and data_colour(coords[qb]) == 1 for qb in targets]
    )
    a, rpe = prm["pitch_nm"], prm["r_pe_nm"]
    d2 = (r * a) ** 2 + rpe**2
    jx = abs(prm["J_pe"]) * (rpe**3 / 2) * np.abs(1 - 3 * rpe**2 / d2) / d2**1.5
    z_par = np.where(same, 0.5, _z(math.pi * jx * t))
    src_is_data = np.array([qb in set(data) for qb in site_qubit])
    src_is_meas = np.array([qb in set(meas) for qb in site_qubit])
    n_sites, n_t = len(sites), len(targets)

    # split the flattened circuit at each round's idle instructions; mode 'check' keeps the
    # independent channel there (validates the chunked simulation against Stim's sampler)
    data_set = set(data)
    chunks = [stim.Circuit()]
    for inst in flat:
        if inst.name == "PAULI_CHANNEL_1":
            if mode == "check":
                chunks[-1].append(inst)
                continue
            if inst.targets_copy()[0].value in data_set:
                chunks.append(stim.Circuit())  # a round starts: events go before this chunk
                plain = [qb for qb, sw in zip(targets, swap_xz, strict=True) if not sw]
                swapped = [qb for qb, sw in zip(targets, swap_xz, strict=True) if sw]
                if plain:
                    chunks[-1].append("PAULI_CHANNEL_1", plain, [0.0, 0.0, pz_res])
                if swapped:
                    chunks[-1].append("PAULI_CHANNEL_1", swapped, [pz_res, 0.0, 0.0])
            continue  # the measure-qubit idle (variant 'all') is replaced as well
        chunks[-1].append(inst)
    errors = done = 0
    batch = 1024
    n_q = flat.num_qubits
    t_index = np.array(targets)
    t_pos = {qb: k for k, qb in enumerate(targets)}
    z_marginal = []
    while done < shots:
        b = min(batch, shots - done)
        sim = stim.FlipSimulator(batch_size=b, num_qubits=n_q, seed=int(rng.integers(2**31)))
        for k, c in enumerate(chunks):
            if k > 0 and mode == "correlated":
                xc = np.zeros((b, n_t), dtype=np.int64)
                zc = np.zeros((b, n_t), dtype=np.int64)
                for q_cat, kick, kind in cats:
                    ev = rng.random((n_sites, b)) < q_cat
                    s_idx, b_idx = np.nonzero(ev)
                    if not s_idx.size:
                        continue
                    hit = rng.random((s_idx.size, n_t)) < z_mol[kick][s_idx]
                    np.add.at(zc, b_idx, hit.astype(np.int64))
                    own = src_is_data[s_idx] | (src_is_meas[s_idx] & on_measure)
                    for s, bb in zip(s_idx[own], b_idx[own], strict=True):
                        col = t_pos[site_qubit[s]]
                        if kind == "flip":  # X or Y on the flipped molecule
                            xc[bb, col] += 1
                            zc[bb, col] += rng.random() < 0.5
                        else:  # leaked, returned in a random state: I, X, Y, Z each 1/4
                            xc[bb, col] += rng.random() < 0.5
                            zc[bb, col] += rng.random() < 0.5
                evp = rng.random((n_sites, b)) < q_p
                s_idx, b_idx = np.nonzero(evp)
                if s_idx.size:
                    hit = rng.random((s_idx.size, n_t)) < z_par[s_idx]
                    np.add.at(zc, b_idx, hit.astype(np.int64))
                xb, zb = (xc.T % 2) == 1, (zc.T % 2) == 1
                xb[swap_xz], zb[swap_xz] = zb[swap_xz], xb[swap_xz].copy()
                xm = np.zeros((n_q, b), dtype=bool)
                zm = np.zeros((n_q, b), dtype=bool)
                xm[t_index, :] = xb
                zm[t_index, :] = zb
                z_marginal.append(float(np.mean(((zc.T % 2) == 1)[: len(data), :])))
                if xm.any():
                    sim.broadcast_pauli_errors(pauli="X", mask=xm)
                if zm.any():
                    sim.broadcast_pauli_errors(pauli="Z", mask=zm)
            if len(c):
                sim.do(c)
        det = sim.get_detector_flips().T
        obs = sim.get_observable_flips().T
        pred = matching.decode_batch(det)
        errors += int(np.sum(np.any(pred != obs, axis=1)))
        done += b
    return {
        "d": d,
        "basis": basis,
        "variant": variant,
        "mode": mode,
        "scale": scale,
        "errors": errors,
        "shots": shots,
        "p_round": per_round(errors / shots, d),
        "z_marginal_events": float(np.mean(z_marginal)) if z_marginal else None,
        "z_residual": pz_res,
    }


# ------------------------------------------------------- 4. S = 3/2 corrections
def s32_channels(prm: dict[str, float], f1: float, encoding: str) -> dict[str, Any]:
    """Idle channel per round with the S = 3/2 molecule and S = 1 partner statistics:
    own relaxation and dephasing from the Lindblad model (Pauli twirl on the encoding,
    leakage separate), own partner's flips (telegraph, 1/2 per flip), neighbour and partner
    flips with Delta m = 1 and 2 kicks; leakage removed by an ideal leakage-reduction step
    each round and counted as a depolarising error."""
    from deep_simulation_r4 import flip_sums
    from scipy.linalg import expm

    from alphaqchip.spin import device_sim as ds

    enc = ds.INNER if encoding == "inner" else ds.OUTER
    relax = ds.NC60Relaxation(prm["T1_e"], f1)
    lv = ds.liouvillian(np.zeros((4, 4), dtype=complex), relax.operators())
    sup = expm(lv * prm["t_round"])
    v = np.zeros((4, 2), dtype=complex)
    for b, m in enumerate(enc):
        v[ds.level_index(1.5, m), b] = 1.0
    paulis = {
        "I": np.eye(2, dtype=complex),
        "X": np.array([[0, 1], [1, 0]], dtype=complex),
        "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
        "Z": np.diag([1.0, -1.0]).astype(complex),
    }
    lam = {}
    for name, p in paulis.items():
        rho = v @ (p / 2.0) @ v.conj().T
        out = (sup @ rho.reshape(-1, order="F")).reshape(4, 4, order="F")
        sub = v.conj().T @ out @ v
        lam[name] = float(np.real(np.trace(p @ sub)))
    leak = 1.0 - lam["I"]
    px = (lam["I"] + lam["X"] - lam["Y"] - lam["Z"]) / 4.0
    py = (lam["I"] - lam["X"] + lam["Y"] - lam["Z"]) / 4.0
    pz = (lam["I"] - lam["X"] - lam["Y"] + lam["Z"]) / 4.0
    fl = flip_sums(prm, f1, enc)
    own_partner = 0.5 * fl["partner"]

    def with_z(split: list[float], f: float) -> list[float]:
        x, y, z = split
        i = 1.0 - x - y - z
        return [x * (1 - f) + y * f, y * (1 - f) + x * f, z * (1 - f) + i * f]

    split = with_z(with_z(with_z([px, py, pz], own_partner), fl["p_nb"]), fl["p_pf"])
    # ideal leakage reduction: a leaked molecule returns in a random encoded state
    split = [s + leak / 4.0 for s in split]
    total = sum(split)
    return {
        "f_rank1": f1,
        "encoding": encoding,
        "own_pauli": [px, py, pz],
        "leak_per_round": leak,
        "own_partner_z": own_partner,
        "p_nb": fl["p_nb"],
        "p_pf": fl["p_pf"],
        "idle": total,
        "split": [s / total for s in split],
    }


# ------------------------------------------------------------------ driver
def qec(args: argparse.Namespace) -> dict[str, Any]:
    from deep_simulation_r4 import r4_parameters

    prm = r4_parameters()
    prm["T2_intr"] = 80e-6 * (prm["T1_e"] / 120e-6)  # library T2 (300 K) x the Orbach factor
    split = [
        prm["idle_x"] / prm["p_idle"],
        prm["idle_x"] / prm["p_idle"],
        prm["idle_z"] / prm["p_idle"],
    ]
    ch = {
        "depolarize1": prm["depolarize1"],
        "depolarize2": prm["depolarize2"],
        "idle": prm["p_idle"],
        "measure": 0.0,
        "reset": prm["reset"],
        "split": split,
    }
    out: dict[str, Any] = {"channels": ch}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        print("1: distance scan (CSS)", flush=True)
        out["distance_css"] = distance_scan(ch, pool, False, (3, 5, 7, 9, 11, 13))
        print(f"   {time.time() - t0:.0f} s", flush=True)
        print("1: distance scan (XZZX)", flush=True)
        out["distance_xzzx"] = distance_scan(ch, pool, True, (3, 5, 7, 9, 11, 13))
        print(f"   {time.time() - t0:.0f} s", flush=True)
        print("2: crossings vs distance pair", flush=True)
        out["crossings"] = [
            crossings(ch, pool, "x", False, [1.2, 1.5, 1.8, 2.1, 2.4, 2.8], (3, 5, 7, 9, 11)),
            crossings(ch, pool, "z", False, [3.0, 4.0, 5.0, 6.0, 7.0, 8.5], (3, 5, 7, 9, 11)),
            crossings(ch, pool, "x", True, [1.5, 2.0, 2.5, 3.0, 3.5, 4.2], (3, 5, 7, 9, 11)),
            crossings(ch, pool, "z", True, [1.5, 2.0, 2.5, 3.0, 3.5, 4.2], (3, 5, 7, 9, 11)),
        ]
        print(f"   {time.time() - t0:.0f} s", flush=True)
        print("3: correlated spin flips", flush=True)
        jobs = []
        for d, shots in ((3, 120_000), (5, 80_000), (7, 40_000)):
            for basis in ("x", "z"):
                for variant in ("data", "all"):
                    for mode in ("independent", "correlated"):
                        jobs.append((ch, prm, d, basis, variant, mode, shots, 11 + d, 1.0))
        out["correlated"] = list(pool.map(correlated_job, jobs))
        print(f"   {time.time() - t0:.0f} s", flush=True)
        print("4: S = 3/2 corrected idle channel", flush=True)
        s32 = []
        for f1 in (0.0, 0.2):
            for enc in ("inner", "outer"):
                c32 = s32_channels(prm, f1, enc)
                ch32 = {**ch, "idle": c32["idle"], "split": c32["split"]}
                c32["crossings_x"] = crossings(
                    ch32, pool, "x", False, [0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.7], (3, 5, 7)
                )["pairs"]
                c32["crossings_z"] = crossings(
                    ch32, pool, "z", False, [0.6, 0.9, 1.3, 1.8, 2.5, 3.5, 5.0], (3, 5, 7)
                )["pairs"]
                c32["crossings_x_xzzx"] = crossings(
                    ch32, pool, "x", True, [0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.7], (3, 5, 7)
                )["pairs"]
                c32["crossings_z_xzzx"] = crossings(
                    ch32, pool, "z", True, [0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.7], (3, 5, 7)
                )["pairs"]
                s32.append(c32)
                print(
                    f"   f1 {f1} {enc}: idle {c32['idle']:.4f} {time.time() - t0:.0f} s", flush=True
                )
        out["s32"] = s32
    print(f"qec layer done in {time.time() - t0:.0f} s", flush=True)
    return out


# ------------------------------------------- second pass: S = 3/2 x correlations
def s32_stats(prm: dict[str, float], f1: float, encoding: str) -> dict[str, float]:
    """Event probabilities per molecule per round by kick |dm| and own effect (in-code flip
    or leak), averaged over the two encoded states, from the S = 3/2 Lindblad model; the
    partner's S = 1 event probability; the molecule's own residual Z (Lindblad, twirled)."""
    from alphaqchip.spin import device_sim as ds

    t = prm["t_round"]
    enc = ds.INNER if encoding == "inner" else ds.OUTER
    w = ds.NC60Relaxation(prm["T1_e"], f1).jump_rates()
    m = [1.5, 0.5, -0.5, -1.5]
    idx = [ds.level_index(1.5, x) for x in enc]
    out: dict[str, float] = {}
    for k in (1, 2):
        for kind in ("flip", "leak"):
            rate = np.mean(
                [
                    sum(
                        w[i, j]
                        for j in range(4)
                        if abs(m[j] - m[i]) == k and ((j in idx) == (kind == "flip")) and j != i
                    )
                    for i in idx
                ]
            )
            out[f"q_{k}_{kind}"] = -math.expm1(-rate * t)
    out["q_partner"] = -math.expm1(-t * 2.0 / (3.0 * prm["T1_p"]))
    out["pz_own"] = s32_channels(prm, f1, encoding)["own_pauli"][2]
    return out


def corr_crossings(
    pool: ProcessPoolExecutor,
    ch: dict[str, float],
    prm: dict[str, float],
    basis: str,
    tailored: bool,
    stats: dict[str, float] | None,
    scales: list[float],
    dists: tuple[int, ...] = (3, 5, 7),
) -> dict[str, Any]:
    shots = {3: 60_000, 5: 40_000, 7: 25_000, 9: 15_000}
    jobs = [
        (ch, prm, d, basis, "data", mode, shots[d], 31 + d + int(100 * s), s, stats, tailored)
        for mode in ("independent", "correlated")
        for s in scales
        for d in dists
    ]
    res = list(pool.map(correlated_job, jobs))
    out: dict[str, Any] = {
        "basis": basis,
        "tailored": tailored,
        "s32": stats is not None,
        "modes": {},
    }
    for mode in ("independent", "correlated"):
        table = {(r["scale"], r["d"]): r["p_round"] for r in res if r["mode"] == mode}
        pairs = []
        for d0, d1 in itertools.pairwise(dists):
            cross = None
            for s0, s1 in itertools.pairwise(scales):
                a0, b0 = table[(s0, d0)], table[(s0, d1)]
                a1, b1 = table[(s1, d0)], table[(s1, d1)]
                if min(a0, b0, a1, b1) <= 0:
                    continue
                r0, r1 = math.log(b0 / a0), math.log(b1 / a1)
                if r0 < 0 <= r1:
                    tt = -r0 / (r1 - r0)
                    cross = math.exp(math.log(s0) + tt * (math.log(s1) - math.log(s0)))
                    break
            pairs.append({"pair": f"{d0}/{d1}", "crossing_scale": cross})
        out["modes"][mode] = {
            "pairs": pairs,
            "scan": [{"scale": s, "d": d, "p_round": table[(s, d)]} for s in scales for d in dists],
        }
    return out


def qec2(args: argparse.Namespace) -> dict[str, Any]:
    from deep_simulation_r4 import r4_parameters

    prm = r4_parameters()
    prm["T2_intr"] = 80e-6 * (prm["T1_e"] / 120e-6)
    split = [
        prm["idle_x"] / prm["p_idle"],
        prm["idle_x"] / prm["p_idle"],
        prm["idle_z"] / prm["p_idle"],
    ]
    ch = {
        "depolarize1": prm["depolarize1"],
        "depolarize2": prm["depolarize2"],
        "idle": prm["p_idle"],
        "measure": 0.0,
        "reset": prm["reset"],
        "split": split,
    }
    out: dict[str, Any] = {}
    t0 = time.time()
    variants = [(0.0, "outer"), (0.0, "inner"), (0.2, "outer"), (0.2, "inner")]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        print("a: S = 3/2 idle channel, crossings (independent)", flush=True)
        s32 = []
        for f1, enc in variants:
            c32 = s32_channels(prm, f1, enc)
            ch32 = {**ch, "idle": c32["idle"], "split": c32["split"]}
            c32["stats"] = s32_stats(prm, f1, enc)
            grids = {
                ("x", False): [0.5, 0.65, 0.8, 0.95, 1.1, 1.3, 1.5],
                ("z", False): [1.5, 2.5, 3.5, 4.5, 6.0, 8.0],
                ("x", True): [0.8, 1.1, 1.4, 1.7, 2.0, 2.4, 2.8],
                ("z", True): [0.8, 1.1, 1.4, 1.7, 2.0, 2.4, 2.8],
            }
            for (basis, tail), scales in grids.items():
                key = f"crossings_{basis}" + ("_xzzx" if tail else "")
                c32[key] = crossings(ch32, pool, basis, tail, scales, (3, 5, 7, 9))["pairs"]
            s32.append(c32)
            print(f"   f1 {f1} {enc}: {time.time() - t0:.0f} s", flush=True)
        out["s32"] = s32
        print("b: correlated vs independent crossings", flush=True)
        corr = []
        cases = [
            (
                "bound",
                None,
                ch,
                {
                    ("x", False): [1.0, 1.25, 1.5, 1.8, 2.1],
                    ("x", True): [1.5, 2.0, 2.5, 3.0, 3.6],
                    ("z", True): [1.5, 2.0, 2.5, 3.0, 3.6],
                },
            ),
        ]
        for f1, enc in ((0.0, "outer"), (0.2, "inner")):
            c32 = next(c for c in s32 if c["f_rank1"] == f1 and c["encoding"] == enc)
            ch32 = {**ch, "idle": c32["idle"], "split": c32["split"]}
            cases.append(
                (
                    f"S=3/2 f1={f1} {enc}",
                    c32["stats"],
                    ch32,
                    {
                        ("x", False): [0.5, 0.65, 0.8, 1.0, 1.2],
                        ("x", True): [0.8, 1.1, 1.4, 1.8, 2.2],
                        ("z", True): [0.8, 1.1, 1.4, 1.8, 2.2],
                    },
                )
            )
        for label, stats, chx, grids in cases:
            for (basis, tail), scales in grids.items():
                r = corr_crossings(pool, chx, prm, basis, tail, stats, scales)
                r["case"] = label
                corr.append(r)
                print(
                    f"   {label} {'XZZX' if tail else 'CSS'} {basis}: {time.time() - t0:.0f} s",
                    flush=True,
                )
        out["corr_crossings"] = corr
    print(f"qec2 done in {time.time() - t0:.0f} s", flush=True)
    return out


# ------------------------------------------- third pass: the operating point (scale 1)
def qec3(args: argparse.Namespace) -> dict[str, Any]:
    """Logical error per round at the actual noise (scale 1) for d = 3..9 under each noise
    model (strict bound; + correlated flips; S = 3/2 statistics; both), CSS and XZZX, both
    memory bases; Lambda and the code size for target logical error rates."""
    from deep_simulation_r4 import r4_parameters

    prm = r4_parameters()
    prm["T2_intr"] = 80e-6 * (prm["T1_e"] / 120e-6)
    split = [
        prm["idle_x"] / prm["p_idle"],
        prm["idle_x"] / prm["p_idle"],
        prm["idle_z"] / prm["p_idle"],
    ]
    ch = {
        "depolarize1": prm["depolarize1"],
        "depolarize2": prm["depolarize2"],
        "idle": prm["p_idle"],
        "measure": 0.0,
        "reset": prm["reset"],
        "split": split,
    }
    models: list[tuple[str, dict[str, float], dict[str, float] | None]] = [
        ("strict bound", ch, None)
    ]
    for f1, enc in ((0.0, "outer"), (0.2, "inner")):
        c32 = s32_channels(prm, f1, enc)
        models.append(
            (
                f"S=3/2 f1={f1} {enc}",
                {**ch, "idle": c32["idle"], "split": c32["split"]},
                s32_stats(prm, f1, enc),
            )
        )
    shots = {3: 80_000, 5: 60_000, 7: 40_000, 9: 25_000}
    jobs = []
    for name, chx, stats in models:
        for tail in (False, True):
            for basis in ("x", "z"):
                for mode in ("independent", "correlated"):
                    for d in (3, 5, 7, 9):
                        jobs.append(
                            (
                                (name, tail, basis, mode),
                                (
                                    chx,
                                    prm,
                                    d,
                                    basis,
                                    "data",
                                    mode,
                                    shots[d],
                                    71 + d,
                                    1.0,
                                    stats,
                                    tail,
                                ),
                            )
                        )
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        res = list(pool.map(correlated_job, [j for _, j in jobs]))
    rows: dict[tuple[str, bool, str, str], list[dict[str, Any]]] = {}
    for (key, _), r in zip(jobs, res, strict=True):
        rows.setdefault(key, []).append(r)
    out = []
    for (name, tail, basis, mode), rs in rows.items():
        fit = fit_lambda(rs)
        out.append(
            {
                "noise": name,
                "code": "XZZX" if tail else "CSS",
                "basis": basis,
                "mode": mode,
                "p_round": {r["d"]: r["p_round"] for r in rs},
                "errors": {r["d"]: r["errors"] for r in rs},
                **fit,
            }
        )
    print(f"qec3 done in {time.time() - t0:.0f} s", flush=True)
    return {"rows": out}
