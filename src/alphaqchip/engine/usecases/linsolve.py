"""Dense linear system Ax = b: LAPACK on the CPU or PyTorch on the GPU, by measurement.

The engine times both routes at n = 512, 1024 and 2048 on this machine and
extrapolates with t = a + b n^3 (LU factorisation). On an Apple M3, LAPACK (Accelerate) beats the
Metal GPU at these sizes, which is why the engine measures instead of assuming. Metal
has no float64, so double precision runs on the CPU. HHL on a QPU is infeasible: it
needs a fault-tolerant machine and efficient state preparation, and it returns
expectation values of the solution rather than the solution itself (Aaronson, Nature
Physics 11, 291 (2015)).

The matrix is synthetic and well conditioned (random / sqrt(n) + 2 I): TOY input.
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

HHL = "Aaronson, 'Read the fine print', Nature Physics 11, 291 (2015)"
MEMORY_SHARE = 0.3  # of physical memory one solve may use (matrix + LU copy + workspace)


def system(n: int, dtype: str, seed: int) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    a = rng.standard_normal((n, n)) / math.sqrt(n) + 2.0 * np.eye(n)
    b = rng.standard_normal(n)
    return a.astype(dtype), b.astype(dtype)


def residual(a: np.ndarray, x: np.ndarray, b: np.ndarray) -> float:
    a64, x64, b64 = a.astype(np.float64), x.astype(np.float64), b.astype(np.float64)
    return float(np.linalg.norm(a64 @ x64 - b64) / np.linalg.norm(b64))


def solve_numpy(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.linalg.solve(a, b)


def solve_torch(a: np.ndarray, b: np.ndarray, device: str) -> np.ndarray:
    import torch

    ta, tb = torch.from_numpy(a).to(device), torch.from_numpy(b).to(device)
    x = torch.linalg.solve(ta, tb)
    if device == "mps":
        torch.mps.synchronize()
    return x.cpu().numpy()


@cache
def _fit(device: str | None, dtype: str) -> tuple[float, float]:
    """(a, b) of t = a + b n^3: the slope from timed solves at n = 1024 and 2048, the
    fixed cost from n = 512 (launch and transfer overheads dominate small solves)."""
    times = {}
    for n in (512, 1024, 2048):
        a, b = system(n, dtype, 0)
        if device is None:
            fn = lambda a=a, b=b: solve_numpy(a, b)  # noqa: E731
        else:
            fn = lambda a=a, b=b: solve_torch(a, b, device)  # noqa: E731
        key = f"linsolve.{device or 'cpu'}.{dtype}.{n}"
        times[n] = measured(key, fn, warmup=fn if device is not None else None)
    slope = max((times[2048] - times[1024]) / (2048**3 - 1024**3), 1e-15)
    return max(times[512] - slope * 512**3, 0.0), slope


class LinearSolve(UseCase):
    id = "compute.linsolve"
    domain = "compute"
    title = "Dense linear system"
    summary = (
        "Solve Ax = b for a dense matrix: the core of simulation and inference workloads. "
        "CPU or GPU is chosen by measured speed on this machine."
    )
    representation = Representation.LINEAR_ALGEBRA
    quality_label = "relative residual |Ax - b| / |b| (lower is better)"
    higher_is_better = False
    synthetic_data = True
    params = (
        Param("n", "Matrix size", "int", 2048, 64, 8192),
        Param("precision", "Precision", "choice", "float32", choices=("float32", "float64")),
        Param("target", "Residual target", "float", 1e-4, 1e-14, 1e-2),
        Param("seed", "Seed", "int", 3, 0, 1_000_000),
    )

    def quality_target(self, p: dict[str, Any]) -> float | None:
        return float(p["target"])

    def _bytes(self, p: dict[str, Any]) -> int:
        return 3 * p["n"] ** 2 * (4 if p["precision"] == "float32" else 8)

    def profile(self, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        return {
            "problem": "dense linear system (LU)",
            "unknowns": p["n"],
            "flops": f"~{2 * p['n'] ** 3 / 3:.2g}",
            "memory": f"~{self._bytes(p) / 1e6:.0f} MB",
            "input": "synthetic well-conditioned matrix (TOY)",
        }

    def routes(self, p: dict[str, Any], env: Environment) -> list[Route]:
        n, dtype = p["n"], p["precision"]
        typical = float(np.finfo(dtype).eps) * math.sqrt(n)
        fits = self._bytes(p) <= MEMORY_SHARE * max(env.memory_bytes, 1)
        quality_note = "residual: typical eps*sqrt(n) for a well-conditioned matrix (stated model)"
        routes: list[Route] = []
        if fits:
            a, b = _fit(None, dtype)
            routes.append(
                Route(
                    "cpu.lapack",
                    Resource.CPU,
                    f"LU solve, {dtype} (NumPy/LAPACK)",
                    AVAILABLE,
                    a + b * n**3,
                    typical,
                    Evidence.MEASURED,
                    f"timed at n = 512, 1024 and 2048, t = a + b n^3; {quality_note}",
                )
            )
        else:
            routes.append(
                Route(
                    "cpu.lapack",
                    Resource.CPU,
                    f"LU solve, {dtype}",
                    "needs HPC",
                    note="does not fit in this machine's memory",
                )
            )
        if not env.gpu:
            routes.append(
                Route(
                    "gpu.torch",
                    Resource.GPU,
                    "LU solve (PyTorch)",
                    "unavailable here",
                    note="no CUDA or Metal GPU found",
                )
            )
        elif env.gpu == "mps" and dtype == "float64":
            routes.append(
                Route(
                    "gpu.torch",
                    Resource.GPU,
                    "LU solve, float64 (PyTorch, mps)",
                    "unavailable here",
                    note="Metal has no float64",
                )
            )
        elif not fits:
            routes.append(
                Route(
                    "gpu.torch",
                    Resource.GPU,
                    "LU solve (PyTorch)",
                    "needs HPC",
                    note="does not fit in this machine's memory",
                )
            )
        else:
            a, b = _fit(env.gpu, dtype)
            routes.append(
                Route(
                    "gpu.torch",
                    Resource.GPU,
                    f"LU solve, {dtype} (PyTorch, {env.gpu})",
                    AVAILABLE,
                    a + b * n**3,
                    typical,
                    Evidence.MEASURED,
                    f"timed at n = 512, 1024 and 2048 after a warm-up, t = a + b n^3; "
                    f"{quality_note}",
                )
            )
        routes += [
            Route(
                "hpc.scalapack",
                Resource.HPC,
                "distributed LU (ScaLAPACK)",
                "not needed" if fits else "needs HPC",
                note="fits on this machine" if fits else "a cluster job; not run from here",
            ),
            Route(
                "qpu.hhl",
                Resource.TSGP_QPU,
                "HHL quantum linear solver",
                "infeasible",
                note="needs a fault-tolerant QPU and efficient state preparation, and returns "
                "expectation values, not x",
                citation=HHL,
                acceptance="not applicable",
            ),
        ]
        return routes

    def run(self, route: Route, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        a, b = system(p["n"], p["precision"], p["seed"])
        start = time.perf_counter()
        if route.id == "cpu.lapack":
            x, device = solve_numpy(a, b), "cpu (LAPACK)"
        elif route.id == "gpu.torch" and env.gpu:
            solve_torch(a[:64, :64], b[:64], env.gpu)  # warm-up outside the timing
            start = time.perf_counter()
            x, device = solve_torch(a, b, env.gpu), env.gpu
        else:
            raise ValueError(f"route {route.id} does not run here")
        seconds = time.perf_counter() - start
        return {
            "device": device,
            "unknowns": p["n"],
            "precision": p["precision"],
            "relative residual": residual(a, x, b),
            "GFLOP/s": (2 * p["n"] ** 3 / 3) / max(seconds, 1e-9) / 1e9,
            "seconds": seconds,
            "input": "synthetic well-conditioned matrix (TOY)",
        }
