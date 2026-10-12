"""Material-specific spin registers built on :class:`alphaqchip.spin.hamiltonian.SpinSystem`.

Lab-frame Hamiltonians with full tensors (no secular approximation), in Hz:
    H = H_Zeeman + H_ZFS + H_hyperfine + H_nuclear (Zeeman, quadrupole) + H_dipolar

**Registers:**
- **NV⁻ centre.**
  - Electron: S = 1, D and E, g; the NV axis is the lab z axis.
  - Host nitrogen: ¹⁴N (I = 1, with A∥, A⊥ and quadrupole P) or ¹⁵N (I = 1/2).
  - ¹³C nuclei: a measured tensor where one exists, otherwise the point-dipole tensor at a
    lattice position (labelled computed).
- **Divacancy / PL6.** S = 1 with its zero-field splitting, plus ²⁹Si and ¹³C nuclei by point
  dipole.
- **N@C₆₀.** S = 3/2 with an axial static splitting where measured, isotropic ¹⁴N/¹⁵N
  hyperfine, and the ¹⁴N quadrupole set to zero (the Td cage).

**Parameters.** Taken from the evidence database (:mod:`alphaqchip.evidence`) by record id, so
every number keeps its provenance. Values that are not usable as parameters raise instead of
entering silently. Point-dipole tensors are labelled as computed (a model). Contact terms of
distant nuclei are neglected, which is valid beyond roughly 0.7 nm for NV ¹³C (Gali et al.
2008, ab initio).
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt
from scipy import constants

from alphaqchip.evidence import EvidenceDB, load_evidence
from alphaqchip.spin.hamiltonian import MU_B_OVER_H, Interaction, Spin, SpinSystem

FloatArray = npt.NDArray[np.float64]

#: gyromagnetic ratios gamma/2pi (Hz/T), sign preserved (IUPAC / NIST values)
GAMMA_N = {"13C": 10.7084e6, "14N": 3.0777e6, "15N": -4.3173e6, "29Si": -8.4655e6}
SPIN_N = {"13C": 0.5, "14N": 1.0, "15N": 0.5, "29Si": 0.5}


def point_dipole_tensor(r_nm: Sequence[float], g_e: float, gamma_n_hz_per_t: float) -> FloatArray:
    """Electron-nuclear point-dipole hyperfine tensor (Hz) for a nucleus at r (nm) from the
    electron spin, in H = S . A . I (h = 1).

    With the electron moment -g muB S and the nuclear moment h gamma_n I:
    A_ij = (mu0 / 4 pi) g_e mu_B gamma_n / r^3 (3 n_i n_j - delta_ij), about 19.9 kHz x
    (3 cos^2 theta - 1) for 13C at 1 nm along the axis (A_zz > 0)."""
    r = np.asarray(r_nm, dtype=float) * 1e-9
    d = float(np.linalg.norm(r))
    n = r / d
    pref = constants.mu_0 / (4 * math.pi) * g_e * constants.physical_constants["Bohr magneton"][0]
    pref *= gamma_n_hz_per_t / d**3  # (T m/A)(J/T)(Hz/T)/m^3 = Hz
    return pref * (3.0 * np.outer(n, n) - np.eye(3))


def axial_tensor(a_par: float, a_perp: float) -> FloatArray:
    return np.diag([a_perp, a_perp, a_par])


@dataclass(frozen=True)
class NuclearSite:
    """A nucleus of a register: isotope and either a measured axial tensor (A_par, A_perp along
    the electron's quantisation axis) or a position for the point-dipole model."""

    name: str
    isotope: str
    a_par_hz: float | None = None
    a_perp_hz: float = 0.0
    position_nm: tuple[float, float, float] | None = None
    provenance: str = "measured"

    def tensor(self, g_e: float) -> FloatArray:
        if self.a_par_hz is not None:
            return axial_tensor(self.a_par_hz, self.a_perp_hz)
        if self.position_nm is None:
            raise ValueError(f"{self.name}: needs a tensor or a position")
        return point_dipole_tensor(self.position_nm, g_e, GAMMA_N[self.isotope])


def _db(db: EvidenceDB | None) -> EvidenceDB:
    return db or load_evidence()


def nv_register(
    *,
    nitrogen: str = "14N",
    carbons: Sequence[NuclearSite] = (),
    strain_e_hz: float = 0.0,
    db: EvidenceDB | None = None,
) -> SpinSystem:
    """NV⁻ electron (S = 1, NV axis = z), its host nitrogen and ¹³C nuclei."""
    db = _db(db)
    d_hz = db.parameter("nv.zfs_D", "GHz") * 1e9
    g = db.parameter("nv.g")
    spins = [Spin("e", 1.0, "electron", g=np.eye(3) * g, zfs_D_hz=d_hz, zfs_E_hz=strain_e_hz)]
    inter: list[Interaction] = []
    if nitrogen in ("14N", "15N"):
        a_par = db.parameter(f"nv.{nitrogen}.A_par", "MHz") * 1e6
        a_perp = db.parameter(f"nv.{nitrogen}.A_perp", "MHz") * 1e6
        spins.append(Spin("N", SPIN_N[nitrogen], "nucleus", gamma_hz_per_t=GAMMA_N[nitrogen]))
        inter.append(Interaction(0, 1, axial_tensor(a_par, a_perp), "hyperfine"))
        if nitrogen == "14N":
            p = db.parameter("nv.14N.P_par", "MHz") * 1e6
            inter.append(Interaction(1, 1, np.diag([0.0, 0.0, p]), "quadrupole"))
    for site in carbons:
        k = len(spins)
        spins.append(
            Spin(site.name, SPIN_N[site.isotope], "nucleus", gamma_hz_per_t=GAMMA_N[site.isotope])
        )
        inter.append(Interaction(0, k, site.tensor(g), "hyperfine"))
    return SpinSystem(spins, inter)


def divacancy_register(
    *,
    zfs_record: str = "sic.pl6.zfs_D",
    nuclei: Sequence[NuclearSite] = (),
    g_e: float = 2.0,
    db: EvidenceDB | None = None,
) -> SpinSystem:
    """S = 1 SiC defect (PL6 by default) with ²⁹Si / ¹³C nuclei (point dipole unless given).
    ``g_e`` = 2.0 (the measured 2.80 MHz/G slope of a single PL6, library)."""
    db = _db(db)
    d_hz = db.parameter(zfs_record, "GHz") * 1e9
    spins = [Spin("e", 1.0, "electron", g=np.eye(3) * g_e, zfs_D_hz=d_hz)]
    inter: list[Interaction] = []
    for site in nuclei:
        k = len(spins)
        spins.append(
            Spin(site.name, SPIN_N[site.isotope], "nucleus", gamma_hz_per_t=GAMMA_N[site.isotope])
        )
        inter.append(Interaction(0, k, site.tensor(g_e), "hyperfine"))
    return SpinSystem(spins, inter)


def nc60_register(
    *,
    nitrogen: str = "15N",
    static_zfs_hz: float | None = None,
    hyperfine_hz: float | None = None,
    g_e: float = 2.0021,
    db: EvidenceDB | None = None,
    zfs_e_hz: float = 0.0,
) -> SpinSystem:
    """N@C₆₀ electron (S = 3/2) with an axial static splitting along z and the isotropic
    nitrogen hyperfine. Default: the measured degenerate lines (D' = 0) and the ¹⁵N hyperfine
    of the evidence database; a derivative's splitting must be passed explicitly (and is a
    what-if unless its source is read)."""
    db = _db(db)
    if static_zfs_hz is None:
        static_zfs_hz = db.parameter("nc60.degenerate_lines", "MHz") * 1e6
    if hyperfine_hz is None:
        if nitrogen != "15N":
            raise ValueError("only the 15N hyperfine is in the evidence database")
        hyperfine_hz = db.parameter("nc60.15N.hyperfine", "MHz") * 1e6
    spins = [
        Spin("e", 1.5, "electron", g=np.eye(3) * g_e, zfs_D_hz=static_zfs_hz, zfs_E_hz=zfs_e_hz),
        Spin("N", SPIN_N[nitrogen], "nucleus", gamma_hz_per_t=GAMMA_N[nitrogen]),
    ]
    return SpinSystem(spins, [Interaction(0, 1, np.eye(3) * hyperfine_hz, "hyperfine")])


def electron_lines(
    system: SpinSystem,
    field_t: Sequence[float],
    window_hz: tuple[float, float],
    min_intensity: float = 1e-2,
) -> list[tuple[float, float]]:
    """Allowed electron-spin transitions (frequency, relative intensity) inside a window."""
    lines = system.transitions(
        np.asarray(field_t, dtype=float),
        drive_spin=0,
        axis="x",
        min_relative_intensity=min_intensity,
    )
    return [(f, i) for f, i, _, _ in lines if window_hz[0] <= f <= window_hz[1]]


__all__ = [
    "GAMMA_N",
    "MU_B_OVER_H",
    "NuclearSite",
    "axial_tensor",
    "divacancy_register",
    "electron_lines",
    "nc60_register",
    "nv_register",
    "point_dipole_tensor",
]
