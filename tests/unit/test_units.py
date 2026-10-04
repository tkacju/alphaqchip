import numpy as np
import pytest

from alphaqchip.core import units


def test_conversion_and_canonical_units() -> None:
    assert units.convert(1.0, "us", "s") == pytest.approx(1e-6)
    assert units.convert(2.0, "MHz/T", "Hz/T") == pytest.approx(2e6)
    assert units.convert(25.0, "degC", "K") == pytest.approx(298.15)
    arr = units.convert(np.array([1.0, 2.0]), "nm", "m")
    np.testing.assert_allclose(arr, [1e-9, 2e-9])
    assert units.canonical_unit("ms") == "s"
    assert units.canonical_unit("mT") == "T"
    assert units.canonical_unit("kW") == "W"
    assert units.canonical_unit("MUSD") == "USD"
    assert units.canonical_unit("") == ""


@pytest.mark.parametrize("bad", ["rad/s", "cycle/s", "deg", "turn", "radian"])
def test_angular_units_rejected(bad: str) -> None:
    with pytest.raises(units.UnitError):
        units.parse_unit(bad)


def test_dimension_checks() -> None:
    units.require_dimension("ms", "s")
    with pytest.raises(units.UnitError):
        units.require_dimension("MHz", "s")
    with pytest.raises(units.UnitError):
        units.convert(1.0, "s", "m")


def test_parse_quantity_string() -> None:
    assert units.parse_quantity_string("300 K") == (300.0, "K")
    assert units.parse_quantity_string("1e-3") == (1e-3, "")
    with pytest.raises(units.UnitError):
        units.parse_quantity_string("three hundred K")


def test_currency_is_its_own_dimension() -> None:
    assert units.convert(1.0, "MUSD", "USD") == pytest.approx(1e6)
    assert not units.same_dimension("USD", "W")
