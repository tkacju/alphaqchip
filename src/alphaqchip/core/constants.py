"""Physical constants (SI) taken from ``scipy.constants`` (CODATA).

These are the only numeric constants used by production physics modules. Any
material- or device-specific number belongs in data files with provenance.
"""

from __future__ import annotations

import scipy.constants as _sc

CODATA_REFERENCE = "scipy.constants (CODATA recommended values)"

PLANCK_H: float = float(_sc.h)  # J s
HBAR: float = float(_sc.hbar)  # J s
BOLTZMANN_K: float = float(_sc.k)  # J / K
BOHR_MAGNETON: float = float(_sc.physical_constants["Bohr magneton"][0])  # J / T
VACUUM_PERMEABILITY: float = float(_sc.mu_0)  # N / A^2
VACUUM_PERMITTIVITY: float = float(_sc.epsilon_0)  # F / m
ELEMENTARY_CHARGE: float = float(_sc.e)  # C
ATOMIC_MASS_UNIT: float = float(_sc.physical_constants["atomic mass constant"][0])  # kg
BOHR_RADIUS: float = float(_sc.physical_constants["Bohr radius"][0])  # m
ELECTRON_VOLT: float = float(_sc.eV)  # J
#: Magnitude of the free-electron g-factor (CODATA lists it with a negative sign).
FREE_ELECTRON_G: float = abs(float(_sc.physical_constants["electron g factor"][0]))
#: Proton gyromagnetic ratio / 2 pi in Hz/T (used to cross-check the nuclear table).
PROTON_GAMMA_HZ_PER_T: float = float(
    _sc.physical_constants["proton gyromag. ratio in MHz/T"][0] * 1e6
)
