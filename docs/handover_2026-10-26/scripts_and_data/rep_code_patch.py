"""How much does picking the best qubits help once error correction sits on top?

Bit-flip repetition-code memory on chains of a real IBM calibration (ibm_kingston,
2026-10-20 export shipped in the Quantivex repo), simulated at circuit level with Stim and
decoded with PyMatching. Every chain uses its own per-qubit and per-edge calibration:
CZ error per edge, sx error per qubit, readout error per qubit, T1/T2 idling during a round.

Assumptions (identical for every chain, so the comparison between chains is robust):
- round = 2 x (CZ + 2 single-qubit gates) + readout; reset folded into the measurement (MR);
- CX = CZ + two sx-class gates on the target: DEPOLARIZE2(p_CZ) + DEPOLARIZE1(2 p_sx);
- idling: Pauli-twirled amplitude and phase damping over the round (T1, T2 per qubit);
- measurement: symmetric flip with the readout assignment error.
"""

from __future__ import annotations

import csv
import json
import math
import random
import sys
import time

import numpy as np
import pymatching
import stim

CSV = sys.argv[1]
OUT = sys.argv[2]
rng = random.Random(1234)


def fl(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


rows = list(csv.DictReader(open(CSV)))
Q = {}
EDGE = {}
for r in rows:
    q = int(r["Qubit"])
    t1_us, t2_us = fl(r["T1 (us)"]), fl(r["T2 (us)"])
    if t1_us is None:
        continue  # no relaxation data: the qubit is left out of every chain
    if t2_us is None:
        t2_us = 2 * t1_us  # missing T2: T1-limited (stated assumption)
    Q[q] = {
        "T1": t1_us * 1e-6,
        "T2": t2_us * 1e-6,
        "ro": fl(r["Readout assignment error "]),
        "sx": fl(r["√x (sx) error "]) or 0.0,
        "t_ro": fl(r["Readout length (ns)"]) * 1e-9,
        "t_1q": fl(r["Single-qubit gate length (ns)"]) * 1e-9,
    }
    errs = dict(i.split(":") for i in (r["CZ error "] or "").split(";") if ":" in i)
    lens = dict(i.split(":") for i in (r["Gate length (ns)"] or "").split(";") if ":" in i)
    for pair, e in errs.items():
        a, b = map(int, pair.split("_"))
        EDGE[frozenset((a, b))] = (float(e), float(lens.get(pair, 68)) * 1e-9)
EDGE = {e: v for e, v in EDGE.items() if all(q in Q for q in e)}
ADJ = {q: set() for q in Q}
for e in EDGE:
    a, b = tuple(e)
    ADJ[a].add(b)
    ADJ[b].add(a)
T_CZ = float(np.median([v[1] for v in EDGE.values()]))
T_1Q = float(np.median([v["t_1q"] for v in Q.values()]))
T_RO = float(np.median([v["t_ro"] for v in Q.values()]))
T_ROUND = 2 * (T_CZ + 2 * T_1Q) + T_RO


def idle(q, t):
    t1, t2 = Q[q]["T1"], Q[q]["T2"]
    pxy = (1 - math.exp(-t / t1)) / 4
    pz = max(0.0, (1 - math.exp(-t / min(t2, 2 * t1))) / 2 - pxy)
    return pxy, pxy, pz


def clip(p):
    return min(max(p, 0.0), 0.5)


def circuit(chain, rounds):
    data = chain[0::2]
    anc = chain[1::2]
    c = stim.Circuit()
    c.append("R", chain)
    for t in range(rounds):
        for q in data:
            c.append("PAULI_CHANNEL_1", [q], idle(q, T_ROUND))
        for layer in (0, 1):
            for i, a in enumerate(anc):
                d = data[i] if layer == 0 else data[i + 1]
                p_cz = EDGE[frozenset((d, a))][0]
                c.append("CX", [d, a])
                c.append("DEPOLARIZE2", [d, a], clip(p_cz))
                c.append("DEPOLARIZE1", [a], clip(2 * Q[a]["sx"]))
        for a in anc:
            c.append("X_ERROR", [a], clip(Q[a]["ro"]))
        c.append("MR", anc)
        n = len(anc)
        for i in range(n):
            if t == 0:
                c.append("DETECTOR", [stim.target_rec(-n + i)])
            else:
                c.append("DETECTOR", [stim.target_rec(-n + i), stim.target_rec(-2 * n + i)])
    for q in data:
        c.append("X_ERROR", [q], clip(Q[q]["ro"]))
    c.append("M", data)
    nd, n = len(data), len(anc)
    for i in range(n):
        c.append(
            "DETECTOR",
            [
                stim.target_rec(-nd + i),
                stim.target_rec(-nd + i + 1),
                stim.target_rec(-nd - n + i),
            ],
        )
    c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-nd)], 0)
    return c


def logical_error_per_round(chain, rounds, min_errors=150, max_shots=3_000_000):
    c = circuit(chain, rounds)
    matcher = pymatching.Matching.from_detector_error_model(
        c.detector_error_model(decompose_errors=True)
    )
    sampler = c.compile_detector_sampler(seed=rng.randrange(2**31))
    shots = errors = 0
    batch = 20_000
    while errors < min_errors and shots < max_shots:
        det, obs = sampler.sample(batch, separate_observables=True)
        pred = matcher.decode_batch(det)
        errors += int(np.sum(pred[:, 0] != obs[:, 0]))
        shots += batch
        batch = min(batch * 2, 500_000)
    p = errors / shots
    per_round = (1 - (1 - 2 * min(p, 0.4999)) ** (1 / rounds)) / 2
    return per_round, errors, shots


def score(chain):
    """Simple calibration score: expected bit-flip-relevant faults per round."""
    data, anc = chain[0::2], chain[1::2]
    s = 0.0
    for i, a in enumerate(anc):
        s += EDGE[frozenset((data[i], a))][0] + EDGE[frozenset((data[i + 1], a))][0]
        s += Q[a]["ro"] + 2 * Q[a]["sx"]
    for q in data:
        s += 2 * idle(q, T_ROUND)[0]  # X and Y flip the repetition code
    return s


def random_chains(length, attempts=20_000):
    found = set()
    nodes = list(Q)
    for _ in range(attempts):
        path = [rng.choice(nodes)]
        while len(path) < length:
            nxt = [n for n in ADJ[path[-1]] if n not in path]
            if not nxt:
                break
            path.append(rng.choice(nxt))
        if len(path) == length:
            key = tuple(path) if path[0] < path[-1] else tuple(reversed(path))
            found.add(key)
    return [list(p) for p in found]


results = {
    "calibration": CSV.rsplit("/", 1)[-1],
    "t_round_us": T_ROUND * 1e6,
    "median_cz": float(np.median([v[0] for v in EDGE.values()])),
    "distances": {},
}
t0 = time.time()
for d in (3, 5, 7, 9):
    chains = random_chains(2 * d - 1)
    scored = sorted(chains, key=score)
    n = len(scored)
    picks = {
        "best": scored[0],
        "top 10%": scored[n // 10],
        "median": scored[n // 2],
        "bottom 10%": scored[(9 * n) // 10],
    }
    row = {"n_chains": n}
    for name, ch in picks.items():
        per_round, err, shots = logical_error_per_round(ch, rounds=d)
        row[name] = {
            "chain": ch,
            "score": score(ch),
            "logical_error_per_round": per_round,
            "errors": err,
            "shots": shots,
        }
        print(f"d={d} {name:10s} score {score(ch):.4f} p_L/round {per_round:.3e} ({err} err / {shots} shots)", flush=True)
    results["distances"][d] = row

# does the score predict the simulated logical error? (d = 5, uniformly sampled chains)
chains5 = random_chains(9)
sample = rng.sample(chains5, 40)
pairs = []
for ch in sample:
    per_round, err, shots = logical_error_per_round(ch, rounds=5, min_errors=100, max_shots=1_000_000)
    pairs.append((score(ch), per_round))
s_rank = np.argsort(np.argsort([p[0] for p in pairs]))
e_rank = np.argsort(np.argsort([p[1] for p in pairs]))
rho = float(np.corrcoef(s_rank, e_rank)[0, 1])
results["spearman_score_vs_logical_d5"] = {"rho": rho, "n": len(pairs)}
print(f"Spearman(score, logical error) at d=5 over 40 random chains: {rho:.3f}", flush=True)
results["walltime_s"] = time.time() - t0
json.dump(results, open(OUT, "w"), indent=1)
print("wrote", OUT)
