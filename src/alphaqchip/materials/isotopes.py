"""Nuclear isotope data (real physical data, not toy).

Spin quantum numbers and gyromagnetic ratios: R. K. Harris et al., "NMR
nomenclature. Nuclear spin properties and conventions for chemical shifts
(IUPAC Recommendations 2001)", Pure Appl. Chem. 73, 1795-1818 (2001), Table 1
(gamma in 1e7 rad s^-1 T^-1, bare-nucleus values).

Natural abundances: IUPAC representative isotopic compositions as tabulated in
M. Berglund and M. E. Wieser, Pure Appl. Chem. 83, 397-410 (2011).

Values are quoted to the precision needed for spin-Hamiltonian bookkeeping.
Verify against the primary tables before any precision use. Only isotopes used
by the framework are listed; extend the table with references, never with
guesses.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

ISOTOPE_REFERENCE = (
    "Harris et al., Pure Appl. Chem. 73, 1795 (2001) [spins, gamma]; "
    "Berglund & Wieser, Pure Appl. Chem. 83, 397 (2011) [abundances]"
)


@dataclass(frozen=True)
class NuclearIsotope:
    symbol: str
    mass_number: int
    spin: float  # nuclear spin quantum number I
    gamma_1e7_rad_per_s_per_T: float  # 0.0 for I = 0
    natural_abundance: float  # fraction, 0..1

    @property
    def label(self) -> str:
        return f"{self.mass_number}{self.symbol}"

    @property
    def gamma_hz_per_t(self) -> float:
        """gamma / (2 pi) in Hz/T (sign preserved)."""
        return self.gamma_1e7_rad_per_s_per_T * 1e7 / (2.0 * math.pi)

    @property
    def has_nuclear_spin(self) -> bool:
        return self.spin > 0


_TABLE: tuple[NuclearIsotope, ...] = (
    NuclearIsotope("H", 1, 0.5, 26.7522128, 0.999885),
    NuclearIsotope("H", 2, 1.0, 4.10662791, 0.000115),
    NuclearIsotope("C", 12, 0.0, 0.0, 0.9893),
    NuclearIsotope("C", 13, 0.5, 6.728284, 0.0107),
    NuclearIsotope("N", 14, 1.0, 1.9337792, 0.99636),
    NuclearIsotope("N", 15, 0.5, -2.71261804, 0.00364),
    NuclearIsotope("O", 16, 0.0, 0.0, 0.99757),
    NuclearIsotope("O", 17, 2.5, -3.62808, 0.00038),
    NuclearIsotope("O", 18, 0.0, 0.0, 0.00205),
    NuclearIsotope("Si", 28, 0.0, 0.0, 0.92223),
    NuclearIsotope("Si", 29, 0.5, -5.3190, 0.04685),
    NuclearIsotope("Si", 30, 0.0, 0.0, 0.03092),
    NuclearIsotope("P", 31, 0.5, 10.8394, 1.0),
)

ISOTOPES: dict[tuple[str, int], NuclearIsotope] = {(i.symbol, i.mass_number): i for i in _TABLE}

_LABEL = re.compile(r"^(?P<mass>\d+)(?P<symbol>[A-Z][a-z]?)$")


class UnknownIsotopeError(KeyError):
    pass


def isotope(symbol: str, mass_number: int) -> NuclearIsotope:
    try:
        return ISOTOPES[(symbol, mass_number)]
    except KeyError as exc:
        raise UnknownIsotopeError(
            f"{mass_number}{symbol} is not in the isotope table ({ISOTOPE_REFERENCE}); "
            "add it with a reference"
        ) from exc


def parse_isotope_label(label: str) -> NuclearIsotope:
    """Parse labels such as ``'15N'`` or ``'13C'``."""
    match = _LABEL.match(label.strip())
    if match is None:
        raise UnknownIsotopeError(f"cannot parse isotope label {label!r}")
    return isotope(match.group("symbol"), int(match.group("mass")))


def natural_abundances(symbol: str) -> dict[int, float]:
    out = {i.mass_number: i.natural_abundance for i in _TABLE if i.symbol == symbol}
    if not out:
        raise UnknownIsotopeError(f"no isotope data for element {symbol!r}")
    return out


def elements() -> list[str]:
    return sorted({i.symbol for i in _TABLE})
