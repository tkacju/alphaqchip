"""Register Hamiltonians against limiting cases and published spectra (spin.registers)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from alphaqchip.evidence import load_evidence
from alphaqchip.spin.registers import (
    GAMMA_N,
    NuclearSite,
    divacancy_register,
    electron_lines,
    nc60_register,
    nv_register,
    point_dipole_tensor,
)

DB = load_evidence()


def _cluster(freqs: list[float], gap: float) -> list[list[float]]:
    groups: list[list[float]] = []
    for f in sorted(freqs):
        if groups and f - groups[-1][-1] < gap:
            groups[-1].append(f)
        else:
            groups.append([f])
    return groups


def test_nv_14n_lines_at_waldherr_field() -> None:
    """Waldherr et al. 2014: 0.62 T along the NV axis, microwaves 'about 15 GHz', 14N splitting
    of the mS = 0 <-> -1 line 2.16 MHz (Felton 2009: A_par = -2.14(7) MHz)."""
    nv = nv_register(nitrogen="14N", db=DB)
    lines = electron_lines(nv, (0.0, 0.0, 0.62), (13e9, 16e9))
    freqs = sorted(f for f, _ in lines)
    assert len(freqs) == 3  # mI = -1, 0, +1
    assert 14.0e9 < freqs[0] < 15.0e9
    spacing = np.diff(freqs)
    assert spacing == pytest.approx([2.16e6, 2.16e6], abs=0.07e6)


def test_nv_13c_register_line_splitting_equals_a_zz() -> None:
    site = NuclearSite("C1", "13C", a_par_hz=413e3, a_perp_hz=0.0)
    nv = nv_register(nitrogen="none", carbons=[site], db=DB)
    freqs = sorted(f for f, _ in electron_lines(nv, (0, 0, 0.62), (13e9, 16e9)))
    assert len(freqs) == 2
    assert freqs[1] - freqs[0] == pytest.approx(413e3, rel=1e-3)


def test_nc60_lines_are_degenerate_up_to_second_order_hyperfine() -> None:
    """15N@C60 at 0.35 T: two manifolds A = 22 MHz apart; within each, the outer lines sit
    A^2 / 2 nu (~25 kHz) from the inner one (second-order hyperfine; Morton 2006)."""
    mol = nc60_register(db=DB)
    nu = 2.0021 * 13.996245e9 * 0.35
    lines = electron_lines(mol, (0, 0, 0.35), (nu - 50e6, nu + 50e6))
    groups = _cluster([f for f, _ in lines], gap=1e6)
    assert len(groups) == 2
    assert np.mean(groups[1]) - np.mean(groups[0]) == pytest.approx(22e6, rel=0.01)
    a = 22e6
    for g in groups:
        assert len(g) == 3
        assert max(g) - min(g) == pytest.approx(2 * a * a / (2 * nu), rel=0.05)


def test_pl6_lines_at_d_plus_minus_zeeman() -> None:
    pl6 = divacancy_register(db=DB)
    b = 0.033
    z = 2.0 * 13.996245e9 * b
    d = 1.3514e9
    freqs = sorted(f for f, _ in electron_lines(pl6, (0, 0, b), (0.1e9, 3e9)))
    assert freqs == pytest.approx([d - z, d + z], rel=1e-6)


def test_point_dipole_magnitude_and_sign() -> None:
    a = point_dipole_tensor((0.0, 0.0, 1.0), 2.0028, GAMMA_N["13C"])
    pref = 1e-7 * 2.0028 * 9.2740100783e-24 * GAMMA_N["13C"] / 1e-27
    assert a[2, 2] == pytest.approx(2 * pref, rel=1e-6)  # along the axis: 3 cos^2 - 1 = 2
    assert a[0, 0] == pytest.approx(-pref, rel=1e-6)
    assert np.trace(a) == pytest.approx(0.0, abs=1e-9)


def test_evidence_refuses_abstract_only_values_as_parameters() -> None:
    rec = DB.by_id("nc60.buckycatcher.zfs")
    assert rec.verified_from == "abstract"
    assert not rec.usable_as_parameter
    with pytest.raises(ValueError, match="not usable"):
        DB.parameter("nc60.buckycatcher.zfs")
    assert DB.parameter("nv.14N.A_par", "MHz") == pytest.approx(-2.14)


def test_evidence_records_are_complete() -> None:
    for r in DB.records:
        assert r.reference and r.method and r.validity
        if r.provenance in ("measured", "transferred") and r.verified_from != "library":
            assert r.doi or r.arxiv
        if r.value is not None and r.quantity in ("T1", "T2_hahn", "T2_star"):
            assert r.unit in ("s", "ms", "us", "ns")
            assert r.temperature_K is not None
    assert math.isclose(len({r.id for r in DB.records}), len(DB.records))


def test_nc60_c9h8o_spectra_match_the_preprint() -> None:
    """Chen et al. ChemRxiv 2026 (full text): with their fitted g, 14N A, D and E, the model gives
    their room-temperature ENDOR lines (6.8, 9.0, 22.8, 24.9 MHz for mS = +1/2, -1/2, +3/2,
    -3/2) and a satellite span of the perpendicular powder peaks close to the 22 G they report."""
    d = DB.parameter("nc60.c9h8o.zfs_D", "MHz") * 1e6
    e = DB.parameter("nc60.c9h8o.zfs_E", "MHz") * 1e6
    a = DB.parameter("nc60.c9h8o.14N.hyperfine", "MHz") * 1e6
    g = DB.parameter("nc60.c9h8o.g")
    mol = nc60_register(nitrogen="14N", static_zfs_hz=d, hyperfine_hz=a, g_e=g, db=DB, zfs_e_hz=e)
    endor = sorted(
        {
            round(f / 1e6, 1)
            for f, _, _, _ in mol.transitions((0, 0, 0.3441), drive_spin=1, axis="y")
            if 1e6 < f < 40e6
        }
    )
    for target in (6.8, 9.0, 22.8, 24.9):
        assert min(abs(x - target) for x in endor) <= 0.15
    # field perpendicular to the ZFS axis, along x (drive along y). With E = 0.39 MHz the span
    # is 22.7 G along x and 24.4 G along y; the paper's powder peaks are 22 G apart.
    lines = mol.transitions((0.3427, 0.0, 0.0), drive_spin=0, axis="y", min_relative_intensity=0.05)
    freqs = sorted(f for f, _, _, _ in lines if 9.4e9 < f < 9.8e9)
    span_hz = freqs[-1] - freqs[0]
    span_g = span_hz / (g * 13.996245e9) * 1e4
    assert span_g == pytest.approx(22.0, abs=1.5)
