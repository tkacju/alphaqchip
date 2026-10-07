"""Backend capabilities and the quantum provider interface of TSGP Fabric.

The strategy (TSGP Hybrid Compute Fabric, sections 4.5 and 5) asks for a stable
provider boundary, so that applications never see partner-specific details. Every
quantum provider implements the same six calls::

    get_capabilities()  estimate_resources()  compile_or_synthesize()
    execute()           get_result()          submit_problem()

Providers here:
* ``EmulatorProvider``: a local statevector simulation of QAOA (classical, labelled as
  emulation everywhere, at most 18 qubits);
* ``ClassiqProvider``: the preferred partner layer for high-level quantum modelling and
  synthesis. Not configured: its API, licence and the artifacts it exchanges (problem
  model, Qmod, circuits, fault-tolerant resource report) are open decisions (section 14),
  so every call says so instead of guessing an API;
* ``TSGPProvider``: the future native backend (roadmap phase P4); no hardware yet.

``capabilities(env)`` lists every backend as a ``BackendCapability`` (section 5).
"""

from __future__ import annotations

import math
import secrets
from dataclasses import asdict, dataclass, field
from enum import StrEnum
from typing import Any

import numpy as np

from alphaqchip.engine.core import Environment

EMULATOR_MAX_QUBITS = 18


class BackendType(StrEnum):
    CPU = "CPU"
    GPU = "GPU"
    HPC = "HPC"
    QPU = "QPU"
    ACCELERATOR = "ACCELERATOR"


@dataclass(frozen=True)
class BackendCapability:
    id: str
    backend_type: BackendType
    provider: str
    available: bool
    status: str
    problem_classes: tuple[str, ...]
    capacity: dict[str, Any] = field(default_factory=dict)
    latency_model: str = ""
    precision: str = ""
    cost_model: str = ""
    emulated: bool = False
    notes: str = ""

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["backend_type"] = self.backend_type.value
        return data


class ProviderUnavailableError(RuntimeError):
    """The provider cannot serve the call (not configured, no hardware)."""


@dataclass(frozen=True)
class Qubo:
    """Weighted MaxCut instance (a QUBO): maximise sum of w_ij over cut edges."""

    n: int
    ei: np.ndarray
    ej: np.ndarray
    w: np.ndarray

    def cut_values(self) -> np.ndarray:
        """Weighted cut of every assignment (2^n values)."""
        total = 1 << self.n
        out = np.empty(total, dtype=np.float64)
        shifts = np.arange(self.n, dtype=np.int64)
        chunk = 1 << 15
        for start in range(0, total, chunk):
            z = np.arange(start, min(start + chunk, total), dtype=np.int64)
            bits = (z[:, None] >> shifts) & 1
            out[start : start + z.size] = ((bits[:, self.ei] != bits[:, self.ej]) * self.w).sum(1)
        return out


def resource_estimate(n: int, edges: int, depth: int) -> dict[str, Any]:
    """Gate-level resources of a depth-p QAOA circuit for an n-vertex, m-edge MaxCut
    (stated model: one ZZ rotation per edge and one X rotation per qubit per layer)."""
    two_qubit = depth * edges
    single = n + depth * n  # initial Hadamards + mixer rotations
    density = edges / max(n * (n - 1) / 2, 1)
    return {
        "logical qubits": n,
        "QAOA layers": depth,
        "two-qubit gates": two_qubit,
        "single-qubit gates": single,
        "connectivity": "all-to-all" if density > 0.5 else f"graph density {density:.2f}",
        "error budget per two-qubit gate": 1.0 / max(two_qubit, 1),
        "model": "one ZZ rotation per edge and one X rotation per qubit per layer; the "
        "error budget keeps the expected number of gate errors below one",
    }


class QuantumProvider:
    """Base of every quantum provider; unconfigured providers raise on every call."""

    id = ""
    name = ""
    status = ""

    def get_capabilities(self) -> BackendCapability:
        raise NotImplementedError

    def estimate_resources(self, problem: Qubo, depth: int) -> dict[str, Any]:
        raise ProviderUnavailableError(f"{self.name}: {self.status}")

    def compile_or_synthesize(self, problem: Qubo, depth: int) -> Any:
        raise ProviderUnavailableError(f"{self.name}: {self.status}")

    def execute(self, program: Any, shots: int | None = None) -> str:
        raise ProviderUnavailableError(f"{self.name}: {self.status}")

    def get_result(self, job_id: str) -> dict[str, Any]:
        raise ProviderUnavailableError(f"{self.name}: {self.status}")

    def submit_problem(self, problem: Qubo, depth: int, shots: int | None = None) -> str:
        return self.execute(self.compile_or_synthesize(problem, depth), shots)


class EmulatorProvider(QuantumProvider):
    """Local statevector emulation of QAOA: a classical simulation, never a QPU result."""

    id = "qpu.emulator"
    name = "local statevector emulator"
    status = "available (classical emulation)"

    def __init__(self, seed: int = 0, restarts: int = 3, maxiter: int = 80) -> None:
        self.seed, self.restarts, self.maxiter = seed, restarts, maxiter
        self._results: dict[str, dict[str, Any]] = {}

    def get_capabilities(self) -> BackendCapability:
        return BackendCapability(
            self.id,
            BackendType.QPU,
            "local",
            True,
            "available (emulated)",
            ("QUBO / MaxCut (QAOA)",),
            {"max qubits": EMULATOR_MAX_QUBITS, "noise": "none (ideal statevector)"},
            "local, no queue",
            "exact statevector, float64",
            "local CPU time",
            emulated=True,
            notes="a classical simulation of what a QPU would run",
        )

    def estimate_resources(self, problem: Qubo, depth: int) -> dict[str, Any]:
        return resource_estimate(problem.n, len(problem.ei), depth)

    def compile_or_synthesize(self, problem: Qubo, depth: int) -> dict[str, Any]:
        if problem.n > EMULATOR_MAX_QUBITS:
            raise ProviderUnavailableError(
                f"{self.name}: 2^{problem.n} amplitudes exceed the "
                f"{EMULATOR_MAX_QUBITS}-qubit limit"
            )
        return {"problem": problem, "depth": depth, "ansatz": "QAOA"}

    def execute(self, program: Any, shots: int | None = None) -> str:
        result = _qaoa(program["problem"], program["depth"], self.seed, self.restarts, self.maxiter)
        job = f"emu-{secrets.token_hex(4)}"
        self._results[job] = result
        return job

    def get_result(self, job_id: str) -> dict[str, Any]:
        return self._results[job_id]


class ClassiqProvider(QuantumProvider):
    """Preferred partner layer (strategy section 3); not configured in this environment."""

    id = "qpu.classiq"
    name = "Classiq"
    status = (
        "not configured: the Classiq SDK and licence are not set up, and the exchanged "
        "artifacts (problem model, Qmod, circuits, fault-tolerant resource report) are an "
        "open decision; the API is mapped during technical diligence"
    )

    def get_capabilities(self) -> BackendCapability:
        return BackendCapability(
            self.id,
            BackendType.QPU,
            "Classiq (partner)",
            False,
            "not configured",
            ("high-level quantum modelling and synthesis", "fault-tolerant resource estimation"),
            {},
            "partner service",
            "",
            "partner licence",
            notes=self.status,
        )


class TSGPProvider(QuantumProvider):
    """The native TSGP QPU backend (roadmap phase P4)."""

    id = "qpu.tsgp"
    name = "TSGP QPU"
    status = "no hardware yet (roadmap phase P4: driver, runtime, capability discovery)"

    def get_capabilities(self) -> BackendCapability:
        return BackendCapability(
            self.id,
            BackendType.QPU,
            "TSGP",
            False,
            "no hardware yet",
            (),
            {},
            "",
            "",
            "",
            notes=self.status,
        )


def _qaoa(problem: Qubo, depth: int, seed: int, restarts: int, maxiter: int) -> dict[str, Any]:
    from scipy.optimize import minimize

    costs = problem.cut_values()
    optimum = float(np.max(costs))
    dim = 1 << problem.n

    def state(params: np.ndarray) -> np.ndarray:
        psi = np.full(dim, 1.0 / math.sqrt(dim), dtype=np.complex128)
        for gamma, beta in zip(params[:depth], params[depth:], strict=True):
            psi = psi * np.exp(-1j * gamma * costs)
            c, s = math.cos(beta), -1j * math.sin(beta)
            tensor = psi.reshape((2,) * problem.n)
            for q in range(problem.n):
                tensor = c * tensor + s * np.flip(tensor, axis=q)
            psi = tensor.reshape(-1)
        return psi

    rng = np.random.default_rng(seed)
    best = None
    for _ in range(restarts):
        x0 = np.concatenate([rng.uniform(0, math.pi, depth), rng.uniform(0, math.pi / 2, depth)])
        res = minimize(
            lambda x: -float(np.abs(state(x)) ** 2 @ costs),
            x0,
            method="COBYLA",
            options={"maxiter": maxiter},
        )
        if best is None or res.fun < best.fun:
            best = res
    assert best is not None
    probs = np.abs(state(best.x)) ** 2
    likeliest = int(np.argmax(probs))
    bits = [(likeliest >> q) & 1 for q in range(problem.n)]
    return {
        "expectation": float(probs @ costs),
        "optimum": optimum,
        "ratio": float(probs @ costs) / optimum if optimum > 0 else 1.0,
        "p_optimal": float(probs[np.isclose(costs, optimum)].sum()),
        "assignment": bits,
        "cut": float(costs[likeliest]),
        "amplitudes": dim,
    }


PROVIDERS: dict[str, QuantumProvider] = {
    p.id: p for p in (EmulatorProvider(), ClassiqProvider(), TSGPProvider())
}


def capabilities(env: Environment) -> list[BackendCapability]:
    """Every backend of this deployment (strategy section 5, BackendCapability)."""
    caps = [
        BackendCapability(
            "cpu.local",
            BackendType.CPU,
            "local",
            True,
            "available",
            (
                "parsing",
                "entity resolution",
                "feature engineering",
                "neural network",
                "graph propagation",
                "QUBO / MaxCut (classical)",
                "dense linear algebra",
            ),
            {"cores": env.cpu_cores, "memory GB": round(env.memory_bytes / 2**30, 1)},
            "local, no queue",
            "float32/float64",
            "local compute",
        ),
        BackendCapability(
            "gpu.local",
            BackendType.GPU,
            "local",
            env.gpu is not None,
            "available" if env.gpu else "no GPU found",
            ("neural network", "graph propagation", "dense linear algebra"),
            {"device": env.gpu_name or "none"},
            "local, kernel-launch overhead per call",
            "float32 only (Metal)" if env.gpu == "mps" else "float32/float64",
            "local compute",
        ),
        BackendCapability(
            "hpc.slurm",
            BackendType.HPC,
            "SLURM",
            env.hpc,
            "SLURM found" if env.hpc else "no cluster configured",
            ("batch jobs (job scripts; never submitted automatically)",),
            {},
            "queue",
            "",
            "allocation",
        ),
        BackendCapability(
            "accelerator.none",
            BackendType.ACCELERATOR,
            "-",
            False,
            "none present",
            (),
            notes="no FPGA or other accelerator configured",
        ),
    ]
    return caps + [p.get_capabilities() for p in PROVIDERS.values()]
