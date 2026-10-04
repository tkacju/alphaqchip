import numpy as np
import pytest

from alphaqchip.core.constants import FREE_ELECTRON_G
from alphaqchip.materials.isotopes import isotope
from alphaqchip.spin.hamiltonian import (
    MU_B_OVER_H,
    Interaction,
    Spin,
    SpinSystem,
    conditional_phase,
    endohedral_pair_system,
    ising_zz,
    spin_operators,
)


@pytest.mark.parametrize("S", [0.5, 1.0, 1.5, 2.5])
def test_spin_operator_algebra(S: float) -> None:
    sx, sy, sz = spin_operators(S)
    np.testing.assert_allclose(sx @ sy - sy @ sx, 1j * sz, atol=1e-12)
    casimir = sx @ sx + sy @ sy + sz @ sz
    np.testing.assert_allclose(casimir, S * (S + 1) * np.eye(round(2 * S + 1)), atol=1e-12)


def test_electron_zeeman_splitting() -> None:
    system = SpinSystem([Spin("e", 0.5, "electron", g=np.eye(3) * FREE_ELECTRON_G)])
    energies, _ = system.eigensystem((0.0, 0.0, 0.35))
    assert energies[1] - energies[0] == pytest.approx(
        FREE_ELECTRON_G * MU_B_OVER_H * 0.35, rel=1e-12
    )


def test_endohedral_esr_lines_split_by_hyperfine() -> None:
    gamma = isotope("N", 15).gamma_hz_per_t
    a = 22e6
    system = endohedral_pair_system(gamma_n_hz_per_t=gamma, hyperfine_hz=a)
    single = SpinSystem(system.spins[:2], [Interaction(0, 1, np.eye(3) * a, "hyperfine")])
    lines = single.transitions((0.0, 0.0, 0.35), drive_spin=0)
    raw = sorted(f for f, rel, *_ in lines if rel > 0.1)
    freqs: list[float] = []
    for f in raw:  # cluster lines split only by second-order hyperfine shifts (< 1 MHz)
        if not freqs or f - freqs[-1] > 1e6:
            freqs.append(f)
    ge = FREE_ELECTRON_G * MU_B_OVER_H * 0.35
    # S = 3/2, I = 1/2: two hyperfine lines at ge ± A/2 (first order), threefold degenerate each
    assert len(freqs) == 2
    assert freqs[0] == pytest.approx(ge - a / 2, rel=2e-4)
    assert freqs[1] == pytest.approx(ge + a / 2, rel=2e-4)
    assert system.dim == 64


def test_cz_time_from_ising_coupling() -> None:
    j = 1e6
    s = SpinSystem(
        [
            Spin("a", 0.5, "electron"),
            Spin("b", 0.5, "electron", g=np.eye(3) * (FREE_ELECTRON_G + 0.01)),
        ],
        [Interaction(0, 1, ising_zz(j))],
    )
    phi = conditional_phase(s, (0.0, 0.0, 0.1), 1.0 / (2 * j), (0, 1, 2, 3))
    assert abs(abs(phi) - np.pi) < 1e-6


def test_qutip_ramsey_matches_analytic() -> None:
    pytest.importorskip("qutip")
    from alphaqchip.spin.hamiltonian import lindblad_ramsey_qutip

    times = np.linspace(0, 3e-6, 7)
    coh = lindblad_ramsey_qutip(0.0, T1=5e-6, T2=2e-6, times=times)
    np.testing.assert_allclose(coh, 0.5 * np.exp(-times / 2e-6), rtol=2e-3, atol=1e-6)
