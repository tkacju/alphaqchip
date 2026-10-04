"""Point defects in crystalline hosts (colour centres, vacancies, donors)."""

from __future__ import annotations

from typing import Literal

from pydantic import Field

from alphaqchip.candidates.base import MaterialBase
from alphaqchip.core.estimate import LengthEstimate


class PointDefectSpec(MaterialBase):
    kind: Literal["point_defect"] = "point_defect"
    host: str = Field(description="Key of the host CrystalHostSpec in Candidate.materials.")
    defect: str = Field(description="e.g. 'NV-', 'V_Si-', 'VV0'")
    site: str | None = Field(
        default=None, description="Lattice site label, e.g. 'h'/'k' in 4H-SiC."
    )
    depth_below_surface: LengthEstimate | None = None
    creation_method: str | None = None
    zero_phonon_line: LengthEstimate | None = Field(default=None, description="ZPL wavelength.")
