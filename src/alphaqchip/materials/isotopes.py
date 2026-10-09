"""Nuclear isotope data (real physical data, not toy).

Spin quantum numbers and gyromagnetic ratios: R. K. Harris et al., "NMR
nomenclature. Nuclear spin properties and conventions for chemical shifts
(IUPAC Recommendations 2001)", Pure Appl. Chem. 73, 1795-1818 (2001), Table 1
(gamma in 1e7 rad s^-1 T^-1, bare-nucleus values).

Natural abundances: IUPAC representative isotopic compositions as tabulated in
M. Berglund and M. E. Wieser, Pure Appl. Chem. 83, 397-410 (2011). For B, F, S,
Cl, Br, I, Fe, Co, Ni, Cu and Zn (added for the nuclear-spin baths of fullerene
co-crystals) only the isotopes with a nuclear spin are listed, with spin, gamma and
abundance from Harris et al. (2001), Tables 1 and 2 (verified 2026-10-09).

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
    # spin-bearing isotopes only (Harris et al. 2001, Tables 1 and 2)
    NuclearIsotope("B", 10, 3.0, 2.8746786, 0.199),
    NuclearIsotope("B", 11, 1.5, 8.5847044, 0.801),
    NuclearIsotope("F", 19, 0.5, 25.18148, 1.0),
    NuclearIsotope("S", 33, 1.5, 2.055685, 0.0076),
    NuclearIsotope("Cl", 35, 1.5, 2.624198, 0.7578),
    NuclearIsotope("Cl", 37, 1.5, 2.184368, 0.2422),
    NuclearIsotope("Br", 79, 1.5, 6.725616, 0.5069),
    NuclearIsotope("Br", 81, 1.5, 7.249776, 0.4931),
    NuclearIsotope("I", 127, 2.5, 5.389573, 1.0),
    NuclearIsotope("Fe", 57, 0.5, 0.8680624, 0.02119),
    NuclearIsotope("Co", 59, 3.5, 6.332, 1.0),
    NuclearIsotope("Ni", 61, 1.5, -2.3948, 0.011399),
    NuclearIsotope("Cu", 63, 1.5, 7.1117890, 0.6917),
    NuclearIsotope("Cu", 65, 1.5, 7.60435, 0.3083),
    NuclearIsotope("Zn", 67, 2.5, 1.676688, 0.0410),
)

ISOTOPES: dict[tuple[str, int], NuclearIsotope] = {(i.symbol, i.mass_number): i for i in _TABLE}

#: Elements listed with their spin-bearing isotopes only (the spinless ones are omitted, so
#: their abundances do not sum to 1); enough for nuclear-spin baths, not for masses.
SPIN_BEARING_ONLY = frozenset({"S", "Fe", "Ni", "Zn"})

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
