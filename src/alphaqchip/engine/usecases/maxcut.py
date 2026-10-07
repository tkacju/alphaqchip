"""MaxCut on a random graph: the standard QAOA benchmark, routed to CPU, GPU or a QPU.

Routes:
* exhaustive search on the CPU (optimal; n <= 22);
* simulated annealing in parallel chains, NumPy on the CPU or PyTorch on the GPU (time
  estimates from micro-benchmarks on this machine);
* QAOA on the TSGP QPU (no backend) or an external QPU (no connector);
* QAOA emulated as a statevector on the CPU: a classical simulation, n <= 18,
  demonstration only.

The graph is synthetic (Erdős-Rényi G(n, p) with a seed): TOY input.
"""

from __future__ import annotations

import math
import time
from functools import cache
from typing import Any

import numpy as np

from alphaqchip.campaign.planner import Representation, Resource
from alphaqchip.engine.core import (
    AVAILABLE,
    Environment,
    Evidence,
    Param,
    Route,
    UseCase,
    measured,
)

EXACT_MAX = 22
EMULATOR_MAX = 18
SA_QUALITY = 0.99  # stated model, checked against the exhaustive optimum when n <= 22
QAOA_P1_BOUND = 0.6924  # <C>/C_max for p = 1 on 3-regular graphs
QAOA_CITATION = "Farhi, Goldstone, Gutmann, arXiv:1411.4028 (2014): p = 1 QAOA on 3-regular graphs"


def random_graph(n: int, p_edge: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    iu, ju = np.triu_indices(n, 1)
    keep = rng.random(iu.size) < p_edge
    return iu[keep], ju[keep]


def cut_values(n: int, ei: np.ndarray, ej: np.ndarray, *, fix_last: bool = True) -> np.ndarray:
    """Cut value of every assignment (vertex n-1 on side 0 when ``fix_last``)."""
    total = 1 << (n - 1 if fix_last else n)
    out = np.empty(total, dtype=np.int32)
    shifts = np.arange(n, dtype=np.int64)
    chunk = 1 << 15
    for start in range(0, total, chunk):
        z = np.arange(start, min(start + chunk, total), dtype=np.int64)
        bits = (z[:, None] >> shifts) & 1
        out[start : start + z.size] = (bits[:, ei] != bits[:, ej]).sum(axis=1)
    return out


def _schedule(steps: int, n: int, degree: float) -> np.ndarray:
    sweeps = max(1, steps // max(n, 1))
    temps = np.geomspace(max(1.0, degree / 2.0), 0.05, sweeps)
    return np.repeat(temps, max(n, 1))[:steps]


def anneal_numpy(adj: np.ndarray, chains: int, sweeps: int, seed: int) -> tuple[int, np.ndarray]:
    """Metropolis annealing, one random vertex per chain and step; best cut and spins."""
    rng = np.random.default_rng(seed)
    n = adj.shape[0]
    m = float(adj.sum() / 2.0)
    spins = rng.choice(np.array([-1.0, 1.0], dtype=np.float32), size=(chains, n))
    fields = spins @ adj
    rows = np.arange(chains)
    temps = _schedule(sweeps * n, n, 2.0 * m / max(n, 1))
    best, best_spins = -1.0, spins[0].copy()
    for step, temp in enumerate(temps):
        idx = rng.integers(0, n, chains)
        gain = spins[rows, idx] * fields[rows, idx]
        accept = (gain >= 0) | (rng.random(chains) < np.exp(np.minimum(gain, 0.0) / temp))
        if accept.any():
            a, i = rows[accept], idx[accept]
            spins[a, i] = -spins[a, i]
            fields[a] += 2.0 * spins[a, i][:, None] * adj[i]
        if (step + 1) % n == 0 or step == len(temps) - 1:
            cuts = m / 2.0 - (spins * fields).sum(axis=1) / 4.0
            k = int(np.argmax(cuts))
            if cuts[k] > best:
                best, best_spins = float(cuts[k]), spins[k].copy()
    return round(best), best_spins


def anneal_torch(
    adj: np.ndarray, chains: int, sweeps: int, seed: int, device: str
) -> tuple[int, np.ndarray]:
    """The same annealing in PyTorch on ``device``."""
    import torch

    gen = torch.Generator(device="cpu").manual_seed(seed)
    n = adj.shape[0]
    m = float(adj.sum() / 2.0)
    a_t = torch.from_numpy(adj).to(device)
    spins = (torch.randint(0, 2, (chains, n), generator=gen) * 2 - 1).float().to(device)
    fields = spins @ a_t
    rows = torch.arange(chains, device=device)
    temps = _schedule(sweeps * n, n, 2.0 * m / max(n, 1))
    idx_all = torch.randint(0, n, (len(temps), chains), generator=gen).to(device)
    u_all = torch.rand((len(temps), chains), generator=gen).to(device)
    best, best_spins = -1.0, spins[0].clone()
    for step, temp in enumerate(temps):
        idx = idx_all[step]
        gain = spins[rows, idx] * fields[rows, idx]
        accept = (gain >= 0) | (u_all[step] < torch.exp(torch.clamp(gain, max=0.0) / float(temp)))
        flip = torch.where(accept, -spins[rows, idx], spins[rows, idx])
        delta = (flip - spins[rows, idx]) / 2.0  # -s on accept, 0 otherwise
        spins[rows, idx] = flip
        fields += 2.0 * delta[:, None] * a_t[idx]
        if (step + 1) % n == 0 or step == len(temps) - 1:
            cuts = m / 2.0 - (spins * fields).sum(dim=1) / 4.0
            k = int(torch.argmax(cuts))
            if float(cuts[k]) > best:
                best, best_spins = float(cuts[k]), spins[k].clone()
    if device == "mps":
        torch.mps.synchronize()
    return round(best), best_spins.cpu().numpy()


def qaoa_emulate(
    n: int,
    ei: np.ndarray,
    ej: np.ndarray,
    depth: int,
    seed: int,
    *,
    restarts: int = 3,
    maxiter: int = 80,
) -> dict[str, Any]:
    """QAOA as a statevector on the CPU (classical simulation of a QPU route)."""
    from scipy.optimize import minimize

    costs = cut_values(n, ei, ej, fix_last=False).astype(np.float64)
    optimum = float(np.max(costs))
    dim = 1 << n

    def state(params: np.ndarray) -> np.ndarray:
        psi = np.full(dim, 1.0 / math.sqrt(dim), dtype=np.complex128)
        for gamma, beta in zip(params[:depth], params[depth:], strict=True):
            psi = psi * np.exp(-1j * gamma * costs)
            c, s = math.cos(beta), -1j * math.sin(beta)
            tensor = psi.reshape((2,) * n)
            for q in range(n):  # exp(-i beta X) on every qubit
                tensor = c * tensor + s * np.flip(tensor, axis=q)
            psi = tensor.reshape(-1)
        return psi

    evaluations = 0

    def negative_expectation(params: np.ndarray) -> float:
        nonlocal evaluations
        evaluations += 1
        return -float(np.abs(state(params)) ** 2 @ costs)

    rng = np.random.default_rng(seed)
    best = None
    for _ in range(restarts):
        x0 = np.concatenate([rng.uniform(0, math.pi, depth), rng.uniform(0, math.pi / 2, depth)])
        res = minimize(negative_expectation, x0, method="COBYLA", options={"maxiter": maxiter})
        if best is None or res.fun < best.fun:
            best = res
    assert best is not None
    probs = np.abs(state(best.x)) ** 2
    expectation = float(probs @ costs)
    likeliest = int(np.argmax(probs))
    return {
        "optimum": optimum,
        "expectation": expectation,
        "ratio": expectation / optimum if optimum > 0 else 1.0,
        "p_optimal": float(probs[costs == optimum].sum()),
        "likeliest_cut": float(costs[likeliest]),
        "gammas": [float(x) for x in best.x[:depth]],
        "betas": [float(x) for x in best.x[depth:]],
        "evaluations": evaluations,
        "amplitudes": dim,
    }


# ------------------------------------------------------------------ calibration
def _bench_graph(n: int) -> np.ndarray:
    ei, ej = random_graph(n, 0.5, 1)
    adj = np.zeros((n, n), dtype=np.float32)
    adj[ei, ej] = adj[ej, ei] = 1.0
    return adj


def _exact_cost_per_unit() -> float:
    ei, ej = random_graph(14, 0.5, 1)
    seconds = measured("maxcut.exact.n14", lambda: cut_values(14, ei, ej))
    return seconds / ((1 << 13) * max(len(ei), 1))


@cache
def _anneal_model(device: str | None) -> tuple[float, float]:
    """(seconds per step, seconds per step and chain-vertex) from two timed runs."""
    adj = _bench_graph(64)

    def run(chains: int) -> None:
        if device is None:
            anneal_numpy(adj, chains, 4, 0)
        else:
            anneal_torch(adj, chains, 4, 0, device)

    key = device or "cpu"
    warmup = (lambda: run(8)) if device is not None else None  # kernel compilation
    t_small = measured(f"maxcut.anneal.{key}.c8", lambda: run(8), warmup=warmup)
    t_large = measured(f"maxcut.anneal.{key}.c512", lambda: run(512))
    steps = 4 * 64
    per_unit = max(t_large - t_small, 1e-9) / (steps * (512 - 8) * 64)
    per_step = max(t_small / steps - per_unit * 8 * 64, 0.0)
    return per_step, per_unit


class MaxCut(UseCase):
    id = "compute.maxcut"
    domain = "compute"
    title = "MaxCut on a random graph"
    summary = (
        "Split a graph's vertices in two to cut as many edges as possible: an NP-hard QUBO "
        "and the standard benchmark for QAOA on quantum processors."
    )
    representation = Representation.OPTIMIZATION
    quality_label = "approximation ratio (cut / best known)"
    synthetic_data = True
    params = (
        Param(
            "n",
            "Vertices",
            "int",
            16,
            4,
            512,
            help="exhaustive search up to 22; QPU emulation up to 18",
        ),
        Param("p_edge", "Edge probability", "float", 0.5, 0.05, 1.0),
        Param("seed", "Graph seed", "int", 7, 0, 1_000_000),
        Param("chains", "Annealing chains", "int", 256, 8, 4096, help="parallel Markov chains"),
        Param("sweeps", "Annealing sweeps", "int", 30, 5, 200),
        Param("qaoa_depth", "QAOA depth p", "int", 2, 1, 3),
        Param("target", "Quality target", "float", 0.98, 0.5, 1.0, help="approximation ratio"),
    )

    def quality_target(self, p: dict[str, Any]) -> float | None:
        return float(p["target"])

    def profile(self, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        ei, _ = random_graph(p["n"], p["p_edge"], p["seed"])
        return {
            "problem": "maximum cut (QUBO)",
            "vertices": p["n"],
            "edges": len(ei),
            "search space": f"2^{p['n'] - 1} assignments",
            "input": "synthetic G(n, p) graph (TOY)",
        }

    def routes(self, p: dict[str, Any], env: Environment) -> list[Route]:
        n, edges = p["n"], len(random_graph(p["n"], p["p_edge"], p["seed"])[0])
        steps = p["sweeps"] * n
        routes: list[Route] = []
        if n <= EXACT_MAX:
            seconds = _exact_cost_per_unit() * (1 << (n - 1)) * max(edges, 1)
            routes.append(
                Route(
                    "cpu.exact",
                    Resource.CPU,
                    "exhaustive search (NumPy)",
                    AVAILABLE,
                    seconds,
                    1.0,
                    Evidence.MEASURED,
                    "timed at n = 14, scaled by 2^(n-1) x edges",
                )
            )
        else:
            routes.append(
                Route(
                    "cpu.exact",
                    Resource.CPU,
                    "exhaustive search (NumPy)",
                    "infeasible",
                    note=f"2^{n - 1} assignments: exhaustive search stops at n = {EXACT_MAX}",
                )
            )
        per_step, per_unit = _anneal_model(None)
        routes.append(
            Route(
                "cpu.anneal",
                Resource.CPU,
                f"simulated annealing, {p['chains']} chains (NumPy)",
                AVAILABLE,
                steps * (per_step + per_unit * p["chains"] * n),
                SA_QUALITY,
                Evidence.MEASURED,
                "timed at 8 and 512 chains (n = 64); quality: stated model, checked against "
                "the exhaustive optimum when n <= 22",
            )
        )
        if env.gpu:
            per_step, per_unit = _anneal_model(env.gpu)
            routes.append(
                Route(
                    "gpu.anneal",
                    Resource.GPU,
                    f"simulated annealing, {p['chains']} chains (PyTorch, {env.gpu})",
                    AVAILABLE,
                    steps * (per_step + per_unit * p["chains"] * n),
                    SA_QUALITY,
                    Evidence.MEASURED,
                    "timed at 8 and 512 chains (n = 64) after a warm-up",
                )
            )
        else:
            routes.append(
                Route(
                    "gpu.anneal",
                    Resource.GPU,
                    "simulated annealing (PyTorch)",
                    "unavailable here",
                    note="no CUDA or Metal GPU found",
                )
            )
        qaoa = f"QAOA, depth {p['qaoa_depth']}"
        routes.append(
            Route(
                "qpu.tsgp",
                Resource.TSGP_QPU,
                qaoa,
                "no backend",
                quality=QAOA_P1_BOUND,
                evidence=Evidence.LITERATURE,
                citation=QAOA_CITATION,
                note="no TSGP QPU backend exists yet",
                acceptance="not run: no backend",
            )
        )
        routes.append(
            Route(
                "qpu.external",
                Resource.EXTERNAL_QPU,
                qaoa,
                "no backend",
                note="no external QPU connector is configured",
                acceptance="not run: no backend",
            )
        )
        if n <= EMULATOR_MAX:
            # one evaluation ~ depth * n passes over 2^n amplitudes; ~250 evaluations
            seconds = 250 * p["qaoa_depth"] * n * (1 << n) * 2e-9
            routes.append(
                Route(
                    "qpu.emulator",
                    Resource.CPU,
                    f"{qaoa}, emulated as a statevector",
                    AVAILABLE,
                    seconds,
                    QAOA_P1_BOUND,
                    Evidence.LITERATURE,
                    f"classical simulation of 2^{n} amplitudes; the expected ratio is the "
                    "p = 1 bound for 3-regular graphs (random graphs differ)",
                    QAOA_CITATION,
                    emulates=Resource.TSGP_QPU,
                )
            )
        else:
            routes.append(
                Route(
                    "qpu.emulator",
                    Resource.CPU,
                    f"{qaoa}, emulated as a statevector",
                    "infeasible",
                    note=f"2^{n} amplitudes: emulation stops at n = {EMULATOR_MAX}",
                    emulates=Resource.TSGP_QPU,
                )
            )
        return routes

    def run(self, route: Route, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        n = p["n"]
        ei, ej = random_graph(n, p["p_edge"], p["seed"])

        def exhaustive_optimum() -> int | None:  # reference for the other routes, untimed
            return int(cut_values(n, ei, ej).max()) if n <= EXACT_MAX else None

        start = time.perf_counter()
        if route.id == "cpu.exact":
            cuts = cut_values(n, ei, ej)
            best = int(cuts.max())
            seconds = time.perf_counter() - start
            return {
                "cut": best,
                "edges": len(ei),
                "ratio": 1.0,
                "reference": "exhaustive optimum",
                "optimal assignments": int((cuts == best).sum()),
                "seconds": seconds,
            }
        if route.id in ("cpu.anneal", "gpu.anneal"):
            adj = np.zeros((n, n), dtype=np.float32)
            adj[ei, ej] = adj[ej, ei] = 1.0
            if route.id == "cpu.anneal":
                best, _ = anneal_numpy(adj, p["chains"], p["sweeps"], p["seed"])
            else:
                assert env.gpu is not None
                # the GPU compiles kernels per tensor shape: warm up at this size, untimed
                anneal_torch(adj, p["chains"], 1, p["seed"], env.gpu)
                start = time.perf_counter()
                best, _ = anneal_torch(adj, p["chains"], p["sweeps"], p["seed"], env.gpu)
            seconds = time.perf_counter() - start
            optimum = exhaustive_optimum()
            reference = optimum if optimum is not None else best
            return {
                "cut": best,
                "edges": len(ei),
                "ratio": best / reference if reference else 1.0,
                "reference": "exhaustive optimum"
                if optimum is not None
                else "best found (no optimum known)",
                "chains": p["chains"],
                "sweeps": p["sweeps"],
                "seconds": seconds,
            }
        if route.id == "qpu.emulator":
            out = qaoa_emulate(n, ei, ej, p["qaoa_depth"], p["seed"])
            seconds = time.perf_counter() - start
            optimum = exhaustive_optimum()
            ratio = out["ratio"]
            if optimum is None:
                acceptance = "not evaluated: no classical optimum at this size"
            elif ratio >= 1.0:
                acceptance = "passed on this instance (emulated): repeat on a QPU at matched budget"
            else:
                acceptance = (
                    f"not passed: QAOA reaches <C>/C* = {ratio:.2f}; the classical baseline "
                    "finds the optimum (ratio 1.00)"
                )
            return {
                "ratio": ratio,
                "p_optimal": out["p_optimal"],
                "amplitudes": out["amplitudes"],
                "acceptance test": acceptance,
                "expected cut <C>": out["expectation"],
                "likeliest cut": out["likeliest_cut"],
                "classical optimum": optimum,
                "gammas": out["gammas"],
                "betas": out["betas"],
                "optimiser evaluations": out["evaluations"],
                "emulated": "classical statevector simulation on the CPU, not a QPU run",
                "seconds": seconds,
                "expectation": out["expectation"],
            }
        raise ValueError(f"route {route.id} does not run here")
