"""Photonic elements: sources, waveguides, cavities, detectors, links.

Detectors matter for the 300 K constraint: superconducting nanowire detectors
need a cryogenic stage even when the rest of a photonic architecture runs warm.
Put such elements on their own ``thermal_stage`` in the component definition.
"""

from __future__ import annotations

from typing import Literal

from alphaqchip.candidates.base import MaterialBase
from alphaqchip.core.estimate import (
    DimensionlessEstimate,
    FrequencyEstimate,
    LengthEstimate,
    ProbabilityEstimate,
)


class PhotonicElementSpec(MaterialBase):
    kind: Literal["photonic"] = "photonic"
    element: Literal[
        "source",
        "waveguide",
        "cavity",
        "detector",
        "fiber",
        "modulator",
        "interconnect",
        "beam_splitter",
    ]
    platform: str | None = None
    wavelength: LengthEstimate | None = None
    loss: ProbabilityEstimate | None = None  # fractional loss through this element
    detector_type: Literal["snspd", "spad", "apd", "pin"] | None = None
    detection_efficiency: ProbabilityEstimate | None = None
    dark_count_rate: FrequencyEstimate | None = None
    purcell_factor: DimensionlessEstimate | None = None
