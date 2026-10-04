"""Phonon interfaces.

Phonons set spin-lattice relaxation (T1) and part of the dephasing at 300 K.
Planned providers: phonopy (harmonic, from DFT/MLIP force constants), MD
velocity autocorrelation with NequIP/MACE (anharmonic, temperature dependent).
The project's earlier MACE-MP-0 MD pipeline (``simulation/quantum/pipeline``
in the parent folder) is the natural first provider to port.

:func:`vacf_dos` is implemented (it is a few lines of exact signal processing);
turning a DOS into T1/T2 requires a spin-phonon coupling model that is *not*
implemented, because its coupling constants must come from data or ab initio
calculations.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.enums import FidelityLevel
from alphaqchip.core.provenance import Provenance

FloatArray = npt.NDArray[np.float64]


class PhononSpectrum(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid", arbitrary_types_allowed=True)
    frequencies_thz: list[float]
    density: list[float] = Field(description="Normalised density of states (arbitrary units).")
    temperature_k: float | None = None
    provenance: Provenance


@runtime_checkable
class PhononProvider(Protocol):
    name: str
    fidelity_level: FidelityLevel

    def spectrum(self, structure_file: str, temperature_k: float) -> PhononSpectrum: ...


def vacf_dos(velocities: FloatArray, timestep_s: float) -> tuple[FloatArray, FloatArray]:
    """Vibrational DOS from velocities of shape (n_steps, n_atoms, 3).

    Returns (frequencies in THz, normalised DOS) using the Wiener-Khinchin
    theorem: the power spectrum of the velocities equals the Fourier transform
    of their autocorrelation.
    """
    v = np.asarray(velocities, dtype=float)
    if v.ndim != 3 or v.shape[-1] != 3:
        raise ValueError("velocities must have shape (n_steps, n_atoms, 3)")
    v = v - v.mean(axis=0, keepdims=True)
    n = v.shape[0]
    spectrum = np.abs(np.fft.rfft(v, n=2 * n, axis=0)) ** 2
    dos = spectrum.sum(axis=(1, 2))
    freqs_thz = np.fft.rfftfreq(2 * n, d=timestep_s) * 1e-12
    norm = np.trapezoid(dos, freqs_thz)
    return freqs_thz, dos / norm if norm > 0 else dos
