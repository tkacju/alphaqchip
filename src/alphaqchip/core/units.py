"""Unit handling built on a single process-wide pint registry.

Conventions (see ``docs/physics_contracts.md``):

* Data models store ``(value, unit-string)``. pint validates and converts at the
  boundaries; vectorised evaluators work on plain numpy arrays expressed in the
  canonical SI unit of each dimension (:data:`CANONICAL_UNITS`).
* **Frequencies are cycles per second (Hz), never angular frequency.** pint treats
  ``radian`` as dimensionless and defines ``cycle = 2*pi*radian``, so it would
  silently convert ``rad/s`` to ``Hz`` with the wrong factor of 2*pi. Units that
  contain angle tokens are therefore rejected in stored quantities.
* ``USD`` is a nominal currency dimension. No inflation or FX is modelled.
"""

from __future__ import annotations

import re
from functools import lru_cache
from typing import Any

import numpy as np
import numpy.typing as npt
import pint

_UREG: Any = pint.UnitRegistry(autoconvert_offset_to_baseunit=True)
_UREG.define("USD = [currency]")
_UREG.define("kUSD = 1000 * USD")
_UREG.define("MUSD = 1000000 * USD")

DIMENSIONLESS = ""

#: Canonical units used inside evaluators, one per physical dimension.
CANONICAL_UNITS: tuple[str, ...] = (
    "",  # dimensionless
    "s",
    "Hz",  # cycles per second
    "m",
    "m**2",
    "K",
    "T",
    "W",
    "J",
    "USD",
    "1/m**3",
    "V/m",
    "Pa",
    "Hz/T",  # gyromagnetic ratio / 2 pi
    "kg",
)

_ANGLE_TOKENS = re.compile(
    r"\b(rad|radian|radians|cycle|cycles|turn|turns|revolution|rpm|deg|degree)\b"
)


class UnitError(ValueError):
    """Raised for invalid, ambiguous or dimension-incompatible units."""


def registry() -> Any:
    """Return the process-wide pint UnitRegistry."""
    return _UREG


def _normalise(unit: str) -> str:
    unit = unit.strip()
    if unit in {"", "1", "dimensionless", "-"}:
        return DIMENSIONLESS
    return unit


@lru_cache(maxsize=1024)
def parse_unit(unit: str) -> Any:
    """Parse and validate a unit string, rejecting angular units (see module doc)."""
    norm = _normalise(unit)
    if norm == DIMENSIONLESS:
        return _UREG.dimensionless
    if _ANGLE_TOKENS.search(norm):
        raise UnitError(
            f"Angular unit in {unit!r} is not allowed in stored quantities. "
            "Store frequencies in Hz (cycles/s); convert angular values with 1/(2*pi) explicitly."
        )
    try:
        parsed = _UREG.parse_units(norm)
    except (
        pint.errors.UndefinedUnitError,
        pint.errors.DefinitionSyntaxError,
        AttributeError,
        TypeError,
        ValueError,
        AssertionError,
    ) as exc:  # pint raises a variety of errors
        raise UnitError(f"Cannot parse unit {unit!r}: {exc}") from exc
    return parsed


def validate_unit(unit: str) -> str:
    """Validate ``unit`` and return its normalised spelling (``""`` for dimensionless)."""
    parse_unit(unit)
    return _normalise(unit)


@lru_cache(maxsize=1024)
def dimensionality(unit: str) -> str:
    """pint dimensionality string, e.g. ``'[time]'`` or ``'dimensionless'``."""
    dim = str(parse_unit(unit).dimensionality)
    return "dimensionless" if dim in {"dimensionless", ""} else dim


def same_dimension(unit_a: str, unit_b: str) -> bool:
    return dimensionality(unit_a) == dimensionality(unit_b)


@lru_cache(maxsize=1)
def _canonical_by_dimension() -> dict[str, str]:
    return {dimensionality(unit): unit for unit in CANONICAL_UNITS}


def canonical_unit(unit: str) -> str:
    """Canonical evaluator unit for the dimension of ``unit``."""
    dim = dimensionality(unit)
    try:
        return _canonical_by_dimension()[dim]
    except KeyError:
        # Fall back to pint's SI base representation.
        base = _UREG.Quantity(1.0, parse_unit(unit)).to_base_units()
        return str(base.units)


@lru_cache(maxsize=4096)
def _factor(from_unit: str, to_unit: str) -> float:
    src, dst = parse_unit(from_unit), parse_unit(to_unit)
    if not _is_multiplicative(src) or not _is_multiplicative(dst):
        raise UnitError("offset units handled separately")
    try:
        return float(_UREG.Quantity(1.0, src).to(dst).magnitude)
    except pint.errors.DimensionalityError as exc:
        raise UnitError(f"Cannot convert {from_unit!r} to {to_unit!r}: {exc}") from exc


def _is_multiplicative(unit: Any) -> bool:
    return bool(_UREG.Quantity(1.0, unit)._is_multiplicative)


def convert(
    value: float | npt.NDArray[np.float64], from_unit: str, to_unit: str
) -> float | npt.NDArray[np.float64]:
    """Convert a float or array between compatible units."""
    if _normalise(from_unit) == _normalise(to_unit):
        return value
    try:
        return value * _factor(from_unit, to_unit)
    except UnitError as exc:
        if "offset units" not in str(exc):
            raise
    quantity = _UREG.Quantity(value, parse_unit(from_unit)).to(parse_unit(to_unit))
    magnitude = quantity.magnitude
    return float(magnitude) if np.ndim(magnitude) == 0 else np.asarray(magnitude, dtype=float)


def convert_scalar(value: float, from_unit: str, to_unit: str) -> float:
    return float(convert(value, from_unit, to_unit))


def require_dimension(unit: str, expected_unit: str, what: str = "quantity") -> None:
    """Raise :class:`UnitError` unless ``unit`` has the dimension of ``expected_unit``."""
    if not same_dimension(unit, expected_unit):
        raise UnitError(
            f"{what} has unit {unit!r} ({dimensionality(unit)}); "
            f"expected dimension of {expected_unit!r} ({dimensionality(expected_unit)})"
        )


_QUANTITY_RE = re.compile(
    r"^\s*(?P<value>[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(?P<unit>.*?)\s*$"
)


def parse_quantity_string(text: str) -> tuple[float, str]:
    """Parse ``"300 K"`` into ``(300.0, "K")``. Unit may be empty (dimensionless)."""
    match = _QUANTITY_RE.match(text)
    if match is None:
        raise UnitError(f"Cannot parse quantity {text!r}; expected '<number> <unit>'")
    unit = validate_unit(match.group("unit"))
    return float(match.group("value")), unit
