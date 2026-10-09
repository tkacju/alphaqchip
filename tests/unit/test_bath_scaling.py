"""Bath-limited T2 from the Kanai et al. (2022) scaling law (alphaqchip.spin.bath_scaling)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from alphaqchip.spin.bath_scaling import bath_t2, element_densities, isotope_t2

ROOT = Path(__file__).resolve().parents[2]


def test_diamond_matches_the_published_table():
    d = json.loads((ROOT / "data/examples/structures/diamond_cod-9008564.json").read_text())
    dens = element_densities(d["cell"], d["symbols"])
    assert dens["C"] == pytest.approx(1.763e23, rel=1e-3)
    result = bath_t2(dens)
    # Kanai et al. (2022), Table 1: 0.89 ms; the law is stated to be within ~20 % of CCE
    assert result.t2_s == pytest.approx(0.89e-3, rel=0.15)
    assert result.dilute
    assert result.limiting == "13C"


def test_isotope_purification_scales_inversely_with_density():
    d = json.loads((ROOT / "data/examples/structures/diamond_cod-9008564.json").read_text())
    dens = element_densities(d["cell"], d["symbols"])
    natural = bath_t2(dens).t2_s
    purified = bath_t2(dens, abundance={"C": {12: 0.999, 13: 0.001}}).t2_s
    assert purified / natural == pytest.approx(0.0107 / 0.001, rel=1e-6)


def test_two_isotopes_combine_in_quadrature_and_dense_baths_are_flagged():
    # 4H-SiC-like densities (mp-11714: 4.848e22 cm^-3 of each element): Kanai Table 1, 1.1 ms
    sic = bath_t2({"Si": 4.848e22, "C": 4.848e22})
    t_si = next(t.t2_s for t in sic.terms if t.label == "29Si")
    t_c = next(t.t2_s for t in sic.terms if t.label == "13C")
    assert sic.t2_s == pytest.approx((t_si**-2 + t_c**-2) ** -0.5)
    assert sic.t2_s == pytest.approx(1.1e-3, rel=0.15)
    # hBN: every B and N isotope carries spin, far outside the dilute range of the fit
    assert not bath_t2({"B": 5.45e22, "N": 5.45e22}).dilute
    assert isotope_t2(1.0, 0.5, 0.0) == float("inf")


def test_unknown_elements_are_not_guessed():
    with pytest.raises(KeyError):
        bath_t2({"Ga": 4.4e22, "N": 4.4e22})
