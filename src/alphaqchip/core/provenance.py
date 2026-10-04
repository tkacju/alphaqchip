"""Provenance: where every number came from, and the run environment that produced it.

Two rules are enforced in code rather than by convention:

1. **Toy taint propagates.** A derived quantity is ``contains_toy`` if any input
   or the producing model is toy. Toy can never be silently laundered away.
2. **Fidelity is the weakest link.** A derived quantity's fidelity is the minimum
   over its (non-neutral) inputs and the producing model.
"""

from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import socket
import subprocess
import sys
from collections.abc import Iterable, Mapping, Sequence
from datetime import UTC, datetime
from functools import lru_cache
from importlib import metadata
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, Field, model_validator

from alphaqchip.core.enums import NEUTRAL_SOURCES, FidelityLevel, MeasurementBasis, SourceType
from alphaqchip.core.redaction import is_secret_name


class ProvenanceError(ValueError):
    """Raised when a provenance record is incomplete for its source type."""


class Provenance(BaseModel):
    """Origin of an estimate."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    source_type: SourceType
    fidelity: FidelityLevel = FidelityLevel.F0_EMPIRICAL
    contains_toy: bool = False
    measurement_basis: MeasurementBasis = MeasurementBasis.NOT_APPLICABLE
    simulator: str | None = None
    simulator_version: str | None = None
    config_hash: str | None = None
    git_commit: str | None = None
    timestamp: datetime | None = None
    reference: str | None = None
    notes: str | None = None
    conditions: dict[str, str] = Field(
        default_factory=dict,
        description="Conditions under which the value applies, e.g. {'temperature': '300 K'}.",
    )
    derived_from: tuple[str, ...] = ()

    @model_validator(mode="before")
    @classmethod
    def _apply_source_rules(cls, data: Any) -> Any:
        if not isinstance(data, Mapping) or "source_type" not in data:
            return data
        data = dict(data)
        source = SourceType(data["source_type"])
        if source is SourceType.TOY:
            data["contains_toy"] = True  # toy can never be declared non-toy
        if source is SourceType.EXPERIMENT:
            data["fidelity"] = FidelityLevel.F6_EXPERIMENT
        return data

    @model_validator(mode="after")
    def _check_reference(self) -> Provenance:
        if (
            self.source_type in {SourceType.LITERATURE, SourceType.EXPERIMENT}
            and not self.reference
        ):
            raise ProvenanceError(
                f"source_type={self.source_type.value!r} requires a non-empty 'reference'"
            )
        return self

    @property
    def is_neutral(self) -> bool:
        """Constants and design choices do not lower the fidelity of derived values."""
        return self.source_type in NEUTRAL_SOURCES

    # ------------------------------------------------------------------ factories
    @classmethod
    def toy(cls, notes: str = "synthetic placeholder value", **kwargs: Any) -> Provenance:
        return cls(source_type=SourceType.TOY, contains_toy=True, notes=notes, **kwargs)

    @classmethod
    def constant(cls, reference: str, notes: str | None = None) -> Provenance:
        return cls(
            source_type=SourceType.PHYSICAL_CONSTANT,
            fidelity=FidelityLevel.F6_EXPERIMENT,
            reference=reference,
            notes=notes,
        )

    @classmethod
    def design(cls, notes: str = "design choice") -> Provenance:
        return cls(
            source_type=SourceType.DESIGN_CHOICE, fidelity=FidelityLevel.F6_EXPERIMENT, notes=notes
        )

    @classmethod
    def derived(
        cls,
        inputs: Sequence[Provenance],
        *,
        producer: str,
        producer_fidelity: FidelityLevel,
        producer_is_toy: bool,
        input_keys: Iterable[str] = (),
        producer_version: str | None = None,
        notes: str | None = None,
    ) -> Provenance:
        """Combine input provenances (taint + weakest-link fidelity)."""
        informative = [p for p in inputs if not p.is_neutral]
        fidelity = min([producer_fidelity, *(p.fidelity for p in informative)])
        contains_toy = producer_is_toy or any(p.contains_toy for p in inputs)
        bases = {p.measurement_basis for p in informative}
        if MeasurementBasis.ENSEMBLE in bases:
            basis = MeasurementBasis.ENSEMBLE
        elif MeasurementBasis.UNKNOWN in bases:
            basis = MeasurementBasis.UNKNOWN
        elif bases == {MeasurementBasis.SINGLE_SYSTEM}:
            basis = MeasurementBasis.SINGLE_SYSTEM
        else:
            basis = MeasurementBasis.NOT_APPLICABLE
        return cls(
            source_type=SourceType.DERIVED,
            fidelity=fidelity,
            contains_toy=contains_toy,
            measurement_basis=basis,
            simulator=producer,
            simulator_version=producer_version,
            notes=notes,
            derived_from=tuple(sorted(set(input_keys))),
        )


# ---------------------------------------------------------------------- hashing
def canonical_json(obj: Any) -> str:
    """Deterministic JSON used for hashing configs and candidates."""
    return json.dumps(_jsonable(obj), sort_keys=True, separators=(",", ":"), default=str)


def _jsonable(obj: Any) -> Any:
    if isinstance(obj, BaseModel):
        return obj.model_dump(mode="json")
    if isinstance(obj, Mapping):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, list | tuple):
        return [_jsonable(v) for v in obj]
    return obj


def stable_hash(obj: Any, length: int = 16) -> str:
    return hashlib.sha256(canonical_json(obj).encode()).hexdigest()[:length]


def config_hash(config: Any) -> str:
    return stable_hash(config, length=16)


# ------------------------------------------------------------------ environment
PACKAGE_DIR = Path(__file__).resolve().parents[1]

#: Packages whose versions are recorded in every run record when installed.
TRACKED_PACKAGES = (
    "alphaqchip",
    "numpy",
    "scipy",
    "pydantic",
    "pint",
    "networkx",
    "hydra-core",
    "omegaconf",
    "pyarrow",
    "duckdb",
    "qutip",
    "stim",
    "pymatching",
    "ase",
    "nequip",
    "mace-torch",
    "torch",
    "torch-geometric",
    "pyscf",
)

SLURM_VARIABLES = (
    "SLURM_JOB_ID",
    "SLURM_JOB_NAME",
    "SLURM_ARRAY_JOB_ID",
    "SLURM_ARRAY_TASK_ID",
    "SLURM_JOB_NODELIST",
    "SLURM_NNODES",
    "SLURM_NTASKS",
    "SLURM_CPUS_PER_TASK",
    "SLURM_GPUS_ON_NODE",
    "SLURM_JOB_PARTITION",
    "CUDA_VISIBLE_DEVICES",
)


class GitInfo(BaseModel):
    model_config = ConfigDict(frozen=True)
    commit: str | None = None
    branch: str | None = None
    dirty: bool | None = None
    root: str | None = None


class HardwareInfo(BaseModel):
    model_config = ConfigDict(frozen=True)
    hostname: str
    platform: str
    machine: str
    cpu_count: int | None
    memory_bytes: int | None
    gpus: list[str] = Field(default_factory=list)


class RunEnvironment(BaseModel):
    """Snapshot of everything needed to reproduce a run."""

    model_config = ConfigDict(frozen=True)
    captured_at: datetime
    python: str
    git: GitInfo
    code_fingerprint: str
    packages: dict[str, str]
    hardware: HardwareInfo
    slurm: dict[str, str]
    environment_variables: dict[str, str]


def _run(cmd: list[str], cwd: Path | None = None) -> str | None:
    try:
        out = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=10, check=True)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip()


def git_info(path: Path = PACKAGE_DIR) -> GitInfo:
    if shutil.which("git") is None:
        return GitInfo()
    root = _run(["git", "rev-parse", "--show-toplevel"], cwd=path)
    if root is None:
        return GitInfo()
    commit = _run(["git", "rev-parse", "HEAD"], cwd=path)
    branch = _run(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=path)
    status = _run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=path)
    return GitInfo(commit=commit, branch=branch, dirty=bool(status) or commit is None, root=root)


@lru_cache(maxsize=1)
def code_fingerprint() -> str:
    """SHA-256 over the package's Python sources.

    Identifies the code even when no git metadata is available (e.g. a tarball
    copied to a compute node).
    """
    digest = hashlib.sha256()
    for file in sorted(PACKAGE_DIR.rglob("*.py")):
        digest.update(str(file.relative_to(PACKAGE_DIR)).encode())
        digest.update(file.read_bytes())
    return digest.hexdigest()[:16]


def package_versions(names: Iterable[str] = TRACKED_PACKAGES) -> dict[str, str]:
    versions: dict[str, str] = {}
    for name in names:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            continue
    return versions


def _memory_bytes() -> int | None:
    try:
        pages = os.sysconf("SC_PHYS_PAGES")
        page_size = os.sysconf("SC_PAGE_SIZE")
        return int(pages * page_size)
    except (ValueError, OSError, AttributeError):
        pass
    out = _run(["sysctl", "-n", "hw.memsize"])
    return int(out) if out and out.isdigit() else None


def _gpus() -> list[str]:
    if shutil.which("nvidia-smi") is None:
        return []
    out = _run(["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"])
    return [line.strip() for line in out.splitlines() if line.strip()] if out else []


def hardware_info() -> HardwareInfo:
    return HardwareInfo(
        hostname=socket.gethostname(),
        platform=platform.platform(),
        machine=platform.machine(),
        cpu_count=os.cpu_count(),
        memory_bytes=_memory_bytes(),
        gpus=_gpus(),
    )


def capture_environment() -> RunEnvironment:
    env_vars = {
        k: v for k, v in os.environ.items() if k.startswith("ALPHAQCHIP_") and not is_secret_name(k)
    }
    return RunEnvironment(
        captured_at=datetime.now(UTC),
        python=sys.version.split()[0],
        git=git_info(),
        code_fingerprint=code_fingerprint(),
        packages=package_versions(),
        hardware=hardware_info(),
        slurm={k: os.environ[k] for k in SLURM_VARIABLES if k in os.environ},
        environment_variables=env_vars,
    )
