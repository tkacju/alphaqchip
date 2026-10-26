"""Traceable evidence database of the room-temperature logical-qubit program.

**What a record holds.** Every number a simulator may use carries:
- its physical quantity and unit, with the measurement uncertainty;
- the conditions: temperature, field, isotope, host, geometry, sample form;
- the method and pulse sequence;
- whether the evidence comes from a single device or an ensemble;
- the primary reference (DOI or arXiv);
- the assumptions made in reading it;
- its provenance, and how it was verified (full text, abstract, or the earlier strict library);
- its domain of validity.

**When a record may become a parameter.** Only when it is measured, transferred or computed
*and* was read from the full text (or from the earlier strict library, itself verified from
full texts). Values known only from an abstract are kept as evidence, never as parameters.
Transferred values carry their original conditions: a value measured elsewhere is never
treated as measured in the target device.

Data: ``configs/evidence/*.yaml``.
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

ROOT = Path(__file__).resolve().parents[3]
EVIDENCE_DIR = ROOT / "configs" / "evidence"

Platform = Literal["nv_diamond", "sic_divacancy", "sic_pl6", "nc60", "nc60_derivative"]
Provenance = Literal["measured", "transferred", "computed", "design", "requirement", "unknown"]
Verified = Literal["full_text", "abstract", "secondary", "library"]


class EvidenceRecord(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    id: str
    platform: Platform
    system: str
    quantity: str
    value: float | None = None
    unit: str = ""
    uncertainty: float | None = Field(default=None, description="1 sigma, same unit")
    temperature_K: float | None = None
    field_T: float | None = None
    isotope: str | None = None
    host: str | None = None
    geometry: str | None = None
    sample_form: str | None = None
    method: str
    pulse_sequence: str | None = None
    basis: Literal["single", "ensemble"]
    reference: str
    doi: str | None = None
    arxiv: str | None = None
    assumptions: str | None = None
    provenance: Provenance
    verified_from: Verified
    validity: str
    notes: str | None = None

    @model_validator(mode="after")
    def _check(self) -> EvidenceRecord:
        if (
            self.provenance in ("measured", "transferred")
            and not (self.doi or self.arxiv)
            and self.verified_from != "library"
        ):
            raise ValueError(f"{self.id}: a measured value needs a DOI or arXiv identifier")
        if self.value is not None and not self.unit and self.quantity not in _DIMENSIONLESS:
            raise ValueError(f"{self.id}: value without a unit")
        return self

    @property
    def usable_as_parameter(self) -> bool:
        """May a simulator use this value as a parameter?"""
        return (
            self.value is not None
            and self.provenance in ("measured", "transferred", "computed")
            and self.verified_from in ("full_text", "library")
        )


_DIMENSIONLESS = {
    "g",
    "gate_error_1q",
    "gate_error_2q",
    "gate_fidelity_1q",
    "gate_fidelity_2q",
    "readout_fidelity",
    "init_fidelity",
    "charge_population",
    "entanglement_fidelity",
    "state_fidelity",
    "pair_yield",
    "contrast",
    "isotope_fraction",
    "efficiency",
    "T2_inner_over_T1",
    "gamma_over_omega",
    "average_fidelity",
}


class EvidenceDB(BaseModel):
    model_config = ConfigDict(frozen=True)

    records: tuple[EvidenceRecord, ...]

    def by_id(self, rid: str) -> EvidenceRecord:
        for r in self.records:
            if r.id == rid:
                return r
        raise KeyError(rid)

    def select(
        self,
        platform: str | None = None,
        quantity: str | None = None,
        usable_only: bool = False,
    ) -> list[EvidenceRecord]:
        return [
            r
            for r in self.records
            if (platform is None or r.platform == platform)
            and (quantity is None or r.quantity == quantity)
            and (not usable_only or r.usable_as_parameter)
        ]

    def parameter(self, rid: str, unit: str | None = None) -> float:
        """The value of a record usable as a parameter (raises otherwise)."""
        r = self.by_id(rid)
        if not r.usable_as_parameter:
            raise ValueError(
                f"{rid}: not usable as a parameter (provenance {r.provenance}, verified from "
                f"{r.verified_from})"
            )
        assert r.value is not None
        if unit is not None and unit != r.unit:
            raise ValueError(f"{rid}: stored in {r.unit}, asked for {unit}")
        return r.value


def load_evidence(paths: Iterable[Path] | None = None) -> EvidenceDB:
    files = list(paths) if paths is not None else sorted(EVIDENCE_DIR.glob("*.yaml"))
    records: list[EvidenceRecord] = []
    for f in files:
        raw = yaml.safe_load(Path(f).read_text()) or {}
        for rec in raw.get("records", []):
            records.append(EvidenceRecord.model_validate(rec))
    ids = [r.id for r in records]
    dup = {i for i in ids if ids.count(i) > 1}
    if dup:
        raise ValueError(f"duplicate evidence ids: {sorted(dup)}")
    return EvidenceDB(records=tuple(records))
