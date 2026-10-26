"""Nuclear-spin-bath-limited Hahn-echo T2 from a published scaling law (no simulation).

Kanai et al., "Generalized scaling of spin qubit coherence in over 12,000 host materials",
PNAS 119, e2121808119 (2022), Eqs. 1-2, fitted to cluster-correlation-expansion (CCE)
results for an electron spin (g_e = 2, S = 1/2) in a dilute nuclear-spin bath:

    T2,i = 1.5e18 |g_i|^-1.6 I_i^-1.1 n_i^-1   (seconds; n_i in cm^-3)
    T2   = (sum_i T2,i^-2)^-1/2

for each spin-bearing isotope i (nuclear g factor g_i, spin I_i, number density n_i).
Stated accuracy: ~20 % against full CCE; valid for n_i < 1e22 cm^-3; quadrupole and
Fermi-contact terms are neglected (the authors call the result a lower bound) and 2D
geometry is not captured. It is an upper bound on a real T2, which other noise (phonons,
surface spins, paramagnetic impurities) only shortens.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from scipy import constants

from alphaqchip.materials.isotopes import ISOTOPES, NuclearIsotope, natural_abundances

KANAI_REFERENCE = "Kanai et al., PNAS 119, e2121808119 (2022), Eqs. 1-2"
KANAI_PREFACTOR_CM3_S = 1.5e18
KANAI_G_EXPONENT = -1.6
KANAI_SPIN_EXPONENT = -1.1
#: the scaling law was fitted for baths more dilute than this (per isotope)
DILUTE_LIMIT_CM3 = 1e22
NUCLEAR_MAGNETON_HZ_PER_T = constants.physical_constants["nuclear magneton in MHz/T"][0] * 1e6


@dataclass(frozen=True)
class IsotopeTerm:
    label: str
    density_cm3: float
    t2_s: float


@dataclass(frozen=True)
class BathT2:
    """Bath-limited Hahn-echo T2 of a host and the isotope terms behind it."""

    t2_s: float
    terms: tuple[IsotopeTerm, ...]
    dilute: bool  # every isotope below DILUTE_LIMIT_CM3 (inside the fitted range)

    @property
    def limiting(self) -> str | None:
        return min(self.terms, key=lambda t: t.t2_s).label if self.terms else None


def nuclear_g_factor(iso: NuclearIsotope) -> float:
    """Nuclear g factor: (gamma / 2 pi) / (mu_N / h)."""
    return iso.gamma_hz_per_t / NUCLEAR_MAGNETON_HZ_PER_T


def isotope_t2(g_factor: float, spin: float, density_cm3: float) -> float:
    """Kanai Eq. 2: Hahn-echo T2 (s) from one isotope of the bath."""
    if density_cm3 <= 0 or spin <= 0:
        return float("inf")
    return float(
        KANAI_PREFACTOR_CM3_S
        * abs(g_factor) ** KANAI_G_EXPONENT
        * spin**KANAI_SPIN_EXPONENT
        / density_cm3
    )


def element_densities(
    cell_angstrom: Sequence[Sequence[float]], symbols: Sequence[str]
) -> dict[str, float]:
    """Number density of each element (cm^-3) of a periodic cell (lattice vectors in A)."""
    volume_cm3 = abs(float(np.linalg.det(np.asarray(cell_angstrom, dtype=float)))) * 1e-24
    out: dict[str, float] = {}
    for s in symbols:
        out[s] = out.get(s, 0.0) + 1.0 / volume_cm3
    return out


def bath_t2(
    element_density_cm3: Mapping[str, float],
    abundance: Mapping[str, Mapping[int, float]] | None = None,
) -> BathT2:
    """Bath-limited T2 (Kanai Eqs. 1-2) for element number densities (cm^-3).

    ``abundance`` overrides the natural isotopic composition of an element (e.g.
    {"C": {13: 0.001}} for isotopically purified diamond). Elements whose spin-bearing
    isotopes are not in the isotope table raise KeyError: no guess is made."""
    terms: list[IsotopeTerm] = []
    for element, n_element in element_density_cm3.items():
        fractions = dict(natural_abundances(element))
        if abundance is not None and element in abundance:
            fractions = dict(abundance[element])
        if not fractions:
            raise KeyError(f"no isotope data for {element} (extend alphaqchip.materials.isotopes)")
        for mass, fraction in fractions.items():
            iso = ISOTOPES.get((element, mass))
            if iso is None:
                raise KeyError(f"isotope {mass}{element} not in the isotope table")
            if not iso.has_nuclear_spin or fraction <= 0:
                continue
            n_i = n_element * fraction
            terms.append(
                IsotopeTerm(iso.label, n_i, isotope_t2(nuclear_g_factor(iso), iso.spin, n_i))
            )
    rate2 = sum(1.0 / t.t2_s**2 for t in terms if np.isfinite(t.t2_s))
    t2 = float("inf") if rate2 == 0 else float(rate2**-0.5)
    dilute = all(t.density_cm3 < DILUTE_LIMIT_CM3 for t in terms)
    return BathT2(t2_s=t2, terms=tuple(terms), dilute=dilute)
