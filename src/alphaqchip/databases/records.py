"""Provenance record of one retrieved database entry."""

from __future__ import annotations

from datetime import datetime
from typing import Any

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import FidelityLevel, MeasurementBasis, SourceType
from alphaqchip.core.provenance import Provenance


class DatabaseRecord(BaseModel):
    model_config = ConfigDict(frozen=True)

    provider: str = Field(description="Short provider id, e.g. 'mp', 'cod', 'pubchem'.")
    database: str
    entry_id: str
    url: str = Field(description="Request URL (never contains credentials).")
    retrieved_at: datetime
    from_cache: bool = False
    level_of_theory: str | None = None
    database_version: str | None = None
    entry_last_modified: str | None = None
    licence: str | None = None
    payload: dict[str, Any] = Field(default_factory=dict)

    @property
    def reference(self) -> str:
        date = self.retrieved_at.date().isoformat()
        modified = (
            f", entry modified {self.entry_last_modified}" if self.entry_last_modified else ""
        )
        return f"{self.database} {self.entry_id}{modified} ({self.url}), retrieved {date}"

    def provenance(
        self,
        *,
        source_type: SourceType = SourceType.SIMULATION,
        fidelity: FidelityLevel = FidelityLevel.F3_DFT,
        notes: str | None = None,
    ) -> Provenance:
        """Provenance for values derived from this record.

        Computed databases (DFT) -> ``simulation`` at F3; experimental databases
        (e.g. COD diffraction structures) -> ``experiment`` (F6); force-field
        conformers (PubChem 3D) -> ``simulation`` at F0.
        """
        parts = [
            p
            for p in (
                self.level_of_theory and f"level of theory: {self.level_of_theory}",
                self.licence and f"licence: {self.licence}",
                notes,
            )
            if p
        ]
        return Provenance(
            source_type=source_type,
            fidelity=fidelity,
            measurement_basis=MeasurementBasis.NOT_APPLICABLE,
            simulator=self.database,
            simulator_version=self.database_version,
            reference=self.reference,
            notes="; ".join(parts) or None,
        )
