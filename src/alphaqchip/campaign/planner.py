"""Workload planner: from each finalist's gaps to the computation (or measurement) that
closes them, and the resource that runs it.

The chain follows data -> problem -> representation -> resource:

* the **problem** of a design is its dossier gaps: critical aspects that are toy,
  missing or heuristic (``alphaqchip.dossier``);
* each gap has resolvers, each with a **representation** (simulation, quantum
  Hamiltonian, optimisation, graph / AI, data) and a **resource** (CPU, GPU, HPC,
  specialised accelerator, external QPU, TSGP QPU, or the lab when only a measurement
  or a literature value can close it);
* the planner picks, per gap, the first resolver that can run (here, or as a job to
  submit on HPC / GPU), falling back to data acquisition; tasks are merged across
  designs. Nothing is submitted automatically: jobs come with their command.

QPU resources are slots for later backends: no resolver runs on a QPU today.
"""

from __future__ import annotations

import importlib.util
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from enum import StrEnum

from alphaqchip.campaign.config import CampaignConfig
from alphaqchip.dossier import AspectResult, Status


class Representation(StrEnum):
    DATA = "data acquisition"
    SIMULATION = "simulation"
    QUANTUM_HAMILTONIAN = "quantum Hamiltonian"
    OPTIMIZATION = "optimization"
    GRAPH_AI = "graph / AI"
    LINEAR_ALGEBRA = "linear algebra"
    DIFFERENTIAL_EQUATIONS = "differential equations"


class Resource(StrEnum):
    CPU = "CPU"
    GPU = "GPU"
    HPC = "HPC"
    ACCELERATOR = "specialized accelerator"
    EXTERNAL_QPU = "external QPU"
    TSGP_QPU = "TSGP QPU"
    LAB = "lab / literature"


def _module(name: str) -> Callable[[], bool]:
    return lambda: importlib.util.find_spec(name) is not None


def _cce() -> bool:
    from alphaqchip.spin.cce import CceUnavailableError, find_python

    try:
        find_python()
    except CceUnavailableError:
        return False
    return True


def _never() -> bool:
    return False


def _always() -> bool:
    return True


@dataclass(frozen=True)
class Resolver:
    name: str
    title: str
    resolves: tuple[str, ...]  # aspect ids, or prefixes ending in "."
    representation: Representation
    resource: Resource
    cost: str
    local: bool  # can run in this process
    available: Callable[[], bool] = _always  # here (local) or on the backend (QPU)
    command: str = ""  # how to run it elsewhere (cluster)
    experiment: str = ""  # SLURM experiment (configs/experiment) that runs it on a cluster

    def handles(self, aspect_id: str) -> bool:
        return any(
            aspect_id == r or (r.endswith(".") and aspect_id.startswith(r)) for r in self.resolves
        )


RESOLVERS: tuple[Resolver, ...] = (
    Resolver(
        "circuit_qec",
        "circuit-level QEC: Stim + PyMatching per noise mix",
        ("qec.noise_model", "qec.logical_error"),
        Representation.SIMULATION,
        Resource.CPU,
        "~2 s per design",
        local=True,
        available=lambda: _module("stim")() and _module("pymatching")(),
        command="alphaqchip evaluate architecture=... physics=circuit",
    ),
    Resolver(
        "cce_bath",
        "nuclear-spin-bath T2 by CCE (PyCCE) on the database structure",
        ("coh.bath",),
        Representation.QUANTUM_HAMILTONIAN,
        Resource.CPU,
        "~20 s per host (cached)",
        local=True,
        available=_cce,
        command="python scripts/cce_t2.py <preset>",
    ),
    Resolver(
        "layout",
        "layout: best lattice + full-pipeline verification (agent training on GPU)",
        ("link.geometry", "gate.crosstalk"),
        Representation.OPTIMIZATION,
        Resource.CPU,
        "~5 s per design; GPU training hours",
        local=True,
        available=_module("torch"),
        command="alphaqchip layout train layout=cluster layout.search_run=<run>",
        experiment="layout_train_gpu",
    ),
    Resolver(
        "dft_hyperfine",
        "hyperfine coupling by DFT (PySCF, calibrated on the free atom)",
        ("spin.hyperfine",),
        Representation.QUANTUM_HAMILTONIAN,
        Resource.HPC,
        "~1 h per molecule on one core",
        local=False,
        available=_module("pyscf"),
        command="alphaqchip slurm-generate experiment=dft_hyperfine_nc60",
        experiment="dft_hyperfine_nc60",
    ),
    Resolver(
        "qpu_chemistry",
        "electronic structure of the spin centre on a QPU (slot, not implemented)",
        ("spin.hyperfine", "spin.zfs", "coh.electron_bath"),
        Representation.QUANTUM_HAMILTONIAN,
        Resource.TSGP_QPU,
        "n/a",
        local=False,
        available=_never,
    ),
    Resolver(
        "measurement",
        "measurement or literature value (no computation closes this gap)",
        (
            "material.",
            "spin.",
            "coh.",
            "optics.",
            "init.",
            "gate.",
            "readout.",
            "link.",
            "interface.",
            "qec.",
            "fab.",
            "system.",
        ),
        Representation.DATA,
        Resource.LAB,
        "experiment / curation",
        local=False,
    ),
)


@dataclass
class Task:
    resolver: Resolver
    status: str  # "run here", "to submit (HPC)", "needs HPC", "needs data", ...
    aspects: set[str] = field(default_factory=set)
    designs: list[str] = field(default_factory=list)
    outcome: dict[str, str] = field(default_factory=dict)  # design -> result text


def gpu_available(setting: str) -> bool:
    if setting == "no":
        return False
    if setting == "yes":
        return True
    try:
        import torch
    except ImportError:
        return False
    return bool(torch.cuda.is_available() or torch.backends.mps.is_available())


def _status(resolver: Resolver, cfg: CampaignConfig) -> str:
    if resolver.resource is Resource.LAB:
        return "needs data"
    if resolver.resource in (Resource.EXTERNAL_QPU, Resource.TSGP_QPU):
        return (
            "no backend" if not (cfg.resources.qpu and resolver.available()) else "to submit (QPU)"
        )
    if resolver.resource is Resource.HPC and not resolver.local:
        # a cluster job runs in the cluster's environment, not in this one
        return "to submit (HPC)" if cfg.resources.hpc else "needs HPC"
    if not resolver.available():
        return "unavailable here"
    if resolver.local and cfg.escalate.run_local:
        return "run here"
    if resolver.resource is Resource.GPU:
        return "run here (GPU)" if gpu_available(cfg.resources.gpu) else "needs GPU"
    return "to run elsewhere"


def gaps(results: Sequence[AspectResult]) -> list[AspectResult]:
    """Critical aspects that are not yet sourced, computed or a design choice."""
    weak = (Status.TOY, Status.MISSING, Status.HEURISTIC)
    return [r for r in results if r.aspect.critical and r.status in weak]


def plan(dossiers: Sequence[tuple[str, Sequence[AspectResult]]], cfg: CampaignConfig) -> list[Task]:
    """Tasks (merged across designs) that close the finalists' gaps."""
    allowed = set(cfg.escalate.resolvers) | {"measurement", "qpu_chemistry"}
    order = [r for r in RESOLVERS if r.name in allowed]
    tasks: dict[str, Task] = {}
    for label, results in dossiers:
        for gap in gaps(results):
            options = [r for r in order if r.handles(gap.aspect.id)]
            runnable = [
                r for r in options if _status(r, cfg) not in ("unavailable here", "no backend")
            ]
            chosen = runnable[0] if runnable else options[-1]
            task = tasks.setdefault(chosen.name, Task(chosen, _status(chosen, cfg)))
            task.aspects.add(gap.aspect.id)
            if label not in task.designs:
                task.designs.append(label)
            # a QPU route stays visible as an option even when it cannot run
            for alt in options:
                if alt.resource in (Resource.EXTERNAL_QPU, Resource.TSGP_QPU) and alt is not chosen:
                    slot = tasks.setdefault(alt.name, Task(alt, _status(alt, cfg)))
                    slot.aspects.add(gap.aspect.id)
                    if label not in slot.designs:
                        slot.designs.append(label)
    priority = {"run here": 0, "run here (GPU)": 1, "to submit (HPC)": 2, "needs GPU": 3}
    return sorted(tasks.values(), key=lambda t: (priority.get(t.status, 5), -len(t.designs)))
