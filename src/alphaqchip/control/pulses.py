"""Pulse descriptions. Rabi frequencies are in Hz: a full Rabi cycle (2 pi
rotation) takes 1/Omega, so a pi pulse takes 1/(2 Omega)."""

from __future__ import annotations

import math
from typing import Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field

FloatArray = npt.NDArray[np.float64]


def pi_pulse_duration(rabi_hz: float | FloatArray) -> FloatArray:
    return 1.0 / (2.0 * np.asarray(rabi_hz, dtype=float))


class RectangularPulse(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    shape: Literal["rectangular"] = "rectangular"
    duration_s: float = Field(gt=0)
    rabi_hz: float = Field(gt=0)
    phase_deg: float = 0.0

    @property
    def rotation_turns(self) -> float:
        """Rotation angle in turns (1 turn = 2 pi)."""
        return self.rabi_hz * self.duration_s


class GaussianPulse(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")
    shape: Literal["gaussian"] = "gaussian"
    sigma_s: float = Field(gt=0)
    truncation_sigmas: float = Field(default=3.0, gt=0)
    peak_rabi_hz: float = Field(gt=0)
    phase_deg: float = 0.0

    @property
    def duration_s(self) -> float:
        return 2.0 * self.truncation_sigmas * self.sigma_s

    @property
    def rotation_turns(self) -> float:
        area = (
            self.sigma_s * math.sqrt(2 * math.pi) * math.erf(self.truncation_sigmas / math.sqrt(2))
        )
        return self.peak_rabi_hz * area
