"""Electronic elements and solid-state electronic qubit devices."""

from __future__ import annotations

from typing import Literal

from pydantic import Field

from alphaqchip.candidates.base import MaterialBase
from alphaqchip.core.estimate import FrequencyEstimate, PowerEstimate


class ElectronicElementSpec(MaterialBase):
    """Classical control / readout electronics attached to a cell."""

    kind: Literal["electronic"] = "electronic"
    element: Literal[
        "awg",
        "microwave_line",
        "readout_amplifier",
        "cmos_controller",
        "photodetector_tia",
        "bias_line",
        "laser_driver",
    ]
    technology: str | None = None
    channels: int | None = Field(default=None, ge=0)
    power_per_channel: PowerEstimate | None = None
    bandwidth: FrequencyEstimate | None = None


class SuperconductingCircuitSpec(MaterialBase):
    kind: Literal["superconducting_circuit"] = "superconducting_circuit"
    circuit: str = Field(description="e.g. 'transmon', 'fluxonium'")
    junction: str | None = None
    substrate: str | None = None


class SemiconductorDeviceSpec(MaterialBase):
    kind: Literal["semiconductor_device"] = "semiconductor_device"
    device: str = Field(description="e.g. 'Si/SiGe quantum dot', 'Si-MOS dot', 'donor'")
    host: str | None = None
