"""Machine-readable run records and flat result rows.

Every command that produces results writes ``run_record.json`` containing the
resolved config and its hash, the environment snapshot (git commit, code
fingerprint, package/simulator versions, hardware, SLURM variables), walltime,
artifact checksums and a summary. Candidate-level results go to Parquet with
one row per evaluated candidate.
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import datetime
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.provenance import RunEnvironment
from alphaqchip.evaluation.interfaces import CandidateEvaluation
from alphaqchip.optimization.objectives import Objective

SCHEMA_VERSION = "0.1"

#: Outputs whose 16th/84th percentiles are stored next to the median.
KEY_OUTPUTS = (
    "noise.p_eff",
    "noise.p_meas",
    "noise.p_reset",
    "noise.p_2q",
    "noise.t_round",
    "qec.logical_error_per_round",
    "qec.logical_error_per_second",
    "cost.total_per_logical_qubit",
    "cost.power_per_logical_qubit",
    "cost.area_per_logical_qubit",
)


class ArtifactRef(BaseModel):
    model_config = ConfigDict(frozen=True)
    name: str
    path: str
    kind: str
    sha256: str
    bytes: int


class RunRecord(BaseModel):
    schema_version: str = SCHEMA_VERSION
    run_id: str
    command: str
    argv: list[str] = Field(default_factory=list)
    status: Literal["running", "completed", "failed"] = "running"
    started_at: datetime
    finished_at: datetime | None = None
    walltime_s: float | None = None
    profile: str
    config: dict[str, Any]
    config_hash: str
    environment: RunEnvironment
    contains_toy: bool = True
    banner: str | None = None
    summary: dict[str, Any] = Field(default_factory=dict)
    artifacts: list[ArtifactRef] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)
    error: str | None = None


def evaluation_row(
    evaluation: CandidateEvaluation,
    objectives: Sequence[Objective],
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Flatten an evaluation into one Parquet row (medians of all outputs + key quantiles)."""
    row: dict[str, Any] = {
        "candidate_id": evaluation.candidate_id,
        "candidate_name": evaluation.candidate_name,
        "family": evaluation.family.value,
        "physics_hash": evaluation.physics_hash,
        "pipeline": evaluation.pipeline,
        "seed": evaluation.seed,
        "n_samples": evaluation.n_samples,
        "feasible": evaluation.feasible,
        "total_violation": evaluation.total_violation,
        "feasibility_probability": evaluation.feasibility_probability,
        "contains_toy": evaluation.contains_toy,
        "min_fidelity": int(evaluation.min_fidelity),
        "stopped_early": evaluation.stopped_early,
        "violated_constraints": ";".join(c.name for c in evaluation.constraints if not c.satisfied),
        "flags": " | ".join(evaluation.flags),
    }
    for obj in objectives:
        row[f"objective.{obj.name}"] = obj.value(evaluation)
    for key, est in evaluation.outputs.items():
        row[f"out.{key}"] = est.statistic("median")
        if key in KEY_OUTPUTS:
            row[f"out.{key}.p16"] = est.statistic("p16")
            row[f"out.{key}.p84"] = est.statistic("p84")
    for outcome in evaluation.constraints:
        row[f"constraint.{outcome.name}"] = outcome.satisfied
    if extra:
        row.update(extra)
    return row
