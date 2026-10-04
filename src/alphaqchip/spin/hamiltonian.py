"""Small spin-Hamiltonian builder (numpy; QuTiP optional).

All Hamiltonians are expressed as H/h in Hz. Terms::

    H = sum_e (muB/h) B . g_e . S_e                 electron Zeeman
      - sum_n gamma_n B . I_n                        nuclear Zeeman (gamma/2pi in Hz/T)
      + sum_e D (Sz^2 - S(S+1)/3) + E (Sx^2 - Sy^2)  zero-field splitting
      + sum_(i,j) S_i . A_ij . S_j                   hyperfine / exchange / dipolar
      + control terms (see :meth:`SpinSystem.control_operator`)

The model is exact linear algebra for the *given* parameters. It is not
quantitatively predictive: parameter values come from data files (toy unless
stated otherwise). Hilbert-space dimension grows as prod(2S+1); a pair of
15N@C60 molecules (S=3/2, I=1/2 each) has dimension 64.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import reduce
from typing import Any, Literal

import numpy as np
import numpy.typing as npt

from alphaqchip.core.constants import BOHR_MAGNETON, FREE_ELECTRON_G, PLANCK_H

ComplexArray = npt.NDArray[np.complex128]
FloatArray = npt.NDArray[np.float64]

MU_B_OVER_H = BOHR_MAGNETON / PLANCK_H  # Hz / T


def spin_operators(S: float) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
    """(Sx, Sy, Sz) for spin S in the basis m = S, S-1, ..., -S (units of hbar)."""
    if S <= 0 or abs(2 * S - round(2 * S)) > 1e-9:
        raise ValueError(f"spin must be a positive multiple of 1/2, got {S}")
    m = np.arange(S, -S - 1, -1.0)
    dim = m.size
    s_plus = np.zeros((dim, dim), dtype=complex)
    for k in range(1, dim):
        # S+ |m> = sqrt(S(S+1) - m(m+1)) |m+1>; basis index k-1 holds m+1.
        s_plus[k - 1, k] = np.sqrt(S * (S + 1) - m[k] * (m[k] + 1))
    s_minus = s_plus.conj().T
    sx = np.asarray(0.5 * (s_plus + s_minus), dtype=complex)
    sy = np.asarray(-0.5j * (s_plus - s_minus), dtype=complex)
    sz = np.asarray(np.diag(m), dtype=complex)
    return sx, sy, sz


@dataclass(frozen=True)
class Spin:
    name: str
    S: float
    kind: Literal["electron", "nucleus"]
    g: FloatArray | None = None  # 3x3 g tensor (electrons)
    gamma_hz_per_t: float | None = None  # gamma/2pi (nuclei), sign preserved
    zfs_D_hz: float = 0.0
    zfs_E_hz: float = 0.0

    @property
    def dim(self) -> int:
        return round(2 * self.S + 1)


@dataclass(frozen=True)
class Interaction:
    """Bilinear coupling S_i . T . S_j with T in Hz."""

    i: int
    j: int
    tensor_hz: FloatArray
    kind: str = "generic"


@dataclass
class SpinSystem:
    spins: list[Spin]
    interactions: list[Interaction] = field(default_factory=list)

    @property
    def dims(self) -> list[int]:
        return [s.dim for s in self.spins]

    @property
    def dim(self) -> int:
        return int(np.prod(self.dims))

    def index(self, name: str) -> int:
        for k, spin in enumerate(self.spins):
            if spin.name == name:
                return k
        raise KeyError(name)

    def embed(self, k: int, op: ComplexArray) -> ComplexArray:
        """Embed a single-spin operator acting on spin k into the full space."""
        mats = [np.eye(d, dtype=complex) for d in self.dims]
        mats[k] = op
        return reduce(np.kron, mats)

    def operators(self, k: int) -> tuple[ComplexArray, ComplexArray, ComplexArray]:
        sx, sy, sz = spin_operators(self.spins[k].S)
        return self.embed(k, sx), self.embed(k, sy), self.embed(k, sz)

    def hamiltonian(self, field_tesla: FloatArray | tuple[float, float, float]) -> ComplexArray:
        b = np.asarray(field_tesla, dtype=float)
        h = np.zeros((self.dim, self.dim), dtype=complex)
        ops = [self.operators(k) for k in range(len(self.spins))]
        for k, spin in enumerate(self.spins):
            sx, sy, sz = ops[k]
            vec = (sx, sy, sz)
            if spin.kind == "electron":
                g = np.eye(3) * FREE_ELECTRON_G if spin.g is None else spin.g
                coeff = MU_B_OVER_H * (b @ g)
                h += sum(coeff[a] * vec[a] for a in range(3))
                if spin.zfs_D_hz or spin.zfs_E_hz:
                    s_sq = spin.S * (spin.S + 1)
                    eye = np.eye(self.dim)
                    h += spin.zfs_D_hz * (sz @ sz - s_sq / 3.0 * eye)
                    h += spin.zfs_E_hz * (sx @ sx - sy @ sy)
            else:
                if spin.gamma_hz_per_t is None:
                    raise ValueError(f"nucleus {spin.name} needs gamma_hz_per_t")
                h -= spin.gamma_hz_per_t * sum(b[a] * vec[a] for a in range(3))
        for inter in self.interactions:
            vi, vj = ops[inter.i], ops[inter.j]
            for a in range(3):
                for c in range(3):
                    if inter.tensor_hz[a, c] != 0.0:
                        h += inter.tensor_hz[a, c] * (vi[a] @ vj[c])
        return h

    def control_operator(self, k: int, axis: Literal["x", "y", "z"] = "x") -> ComplexArray:
        """Operator multiplying a drive amplitude (Hz) on spin k: H_c = Omega(t) * S_axis."""
        sx, sy, sz = self.operators(k)
        return {"x": sx, "y": sy, "z": sz}[axis]

    def eigensystem(
        self, field_tesla: FloatArray | tuple[float, float, float]
    ) -> tuple[FloatArray, ComplexArray]:
        energies, vectors = np.linalg.eigh(self.hamiltonian(field_tesla))
        return energies, vectors

    def transitions(
        self,
        field_tesla: FloatArray | tuple[float, float, float],
        drive_spin: int,
        axis: Literal["x", "y", "z"] = "x",
        min_relative_intensity: float = 1e-3,
    ) -> list[tuple[float, float, int, int]]:
        """Allowed transitions under a drive on ``drive_spin``.

        Returns (frequency Hz, relative intensity, level a, level b) tuples.
        """
        energies, vectors = self.eigensystem(field_tesla)
        op = vectors.conj().T @ self.control_operator(drive_spin, axis) @ vectors
        intensity = np.abs(op) ** 2
        top = float(intensity.max()) or 1.0
        out = []
        for a in range(self.dim):
            for b in range(a + 1, self.dim):
                rel = float(intensity[a, b] / top)
                if rel >= min_relative_intensity:
                    out.append((float(energies[b] - energies[a]), rel, a, b))
        return sorted(out)

    def propagator(
        self, field_tesla: FloatArray | tuple[float, float, float], t: float
    ) -> ComplexArray:
        """U = exp(-i 2 pi H t) for time-independent H (H in Hz)."""
        energies, vectors = self.eigensystem(field_tesla)
        phases = np.exp(-2j * np.pi * energies * t)
        return (vectors * phases) @ vectors.conj().T

    def to_qutip(self, field_tesla: FloatArray | tuple[float, float, float]) -> Any:
        """Return the Hamiltonian as a ``qutip.Qobj`` (requires the ``spin`` extra)."""
        try:
            import qutip
        except ImportError as exc:  # pragma: no cover - exercised only without qutip
            raise ImportError('QuTiP is optional: pip install -e ".[spin]"') from exc
        dims = self.dims
        return qutip.Qobj(self.hamiltonian(field_tesla), dims=[dims, dims])


def isotropic(value_hz: float) -> FloatArray:
    return np.eye(3) * value_hz


def ising_zz(value_hz: float) -> FloatArray:
    t = np.zeros((3, 3))
    t[2, 2] = value_hz
    return t


def endohedral_pair_system(
    *,
    electron_spin: float = 1.5,
    nuclear_spin: float = 0.5,
    g_e: float = FREE_ELECTRON_G,
    gamma_n_hz_per_t: float,
    hyperfine_hz: float,
    zfs_D_hz: float = 0.0,
    ee_tensor_hz: FloatArray | None = None,
) -> SpinSystem:
    """Two endohedral molecules: (e1, n1, e2, n2) with isotropic hyperfine e-n and an e-e tensor.

    Represents the chain nuclear memory <-hyperfine-> electron <-e-e-> electron
    <-hyperfine-> nuclear memory.
    """
    g = np.eye(3) * g_e
    spins = [
        Spin("e1", electron_spin, "electron", g=g, zfs_D_hz=zfs_D_hz),
        Spin("n1", nuclear_spin, "nucleus", gamma_hz_per_t=gamma_n_hz_per_t),
        Spin("e2", electron_spin, "electron", g=g, zfs_D_hz=zfs_D_hz),
        Spin("n2", nuclear_spin, "nucleus", gamma_hz_per_t=gamma_n_hz_per_t),
    ]
    interactions = [
        Interaction(0, 1, isotropic(hyperfine_hz), "hyperfine"),
        Interaction(2, 3, isotropic(hyperfine_hz), "hyperfine"),
    ]
    if ee_tensor_hz is not None:
        interactions.append(
            Interaction(0, 2, np.asarray(ee_tensor_hz, dtype=float), "electron-electron")
        )
    return SpinSystem(spins, interactions)


def conditional_phase(
    system: SpinSystem,
    field_tesla: tuple[float, float, float],
    t: float,
    basis_states: tuple[int, int, int, int],
) -> float:
    """Conditional phase phi_00 + phi_11 - phi_01 - phi_10 (radians, wrapped) accumulated by
    free evolution for the four computational basis states given as Hilbert-space indices."""
    u = system.propagator(field_tesla, t)
    phases = [np.angle(u[k, k]) for k in basis_states]
    phi = phases[0] + phases[3] - phases[1] - phases[2]
    return float(np.angle(np.exp(1j * phi)))


def lindblad_ramsey_qutip(
    detuning_hz: float, T1: float, T2: float, times: FloatArray
) -> FloatArray:
    """Ramsey coherence |<sigma_->| of one spin-1/2 under T1/T2 via QuTiP ``mesolve``.

    Collapse operators: sqrt(1/T1) sigma_- and sqrt(1/(2 T_phi)) sigma_z with
    1/T_phi = 1/T2 - 1/(2 T1). Analytic result: 0.5 * exp(-t / T2).
    """
    try:
        import qutip
    except ImportError as exc:  # pragma: no cover
        raise ImportError('QuTiP is optional: pip install -e ".[spin]"') from exc
    if T2 > 2 * T1:
        raise ValueError("T2 must not exceed 2*T1")
    sm = qutip.destroy(2)
    sz = qutip.sigmaz()
    h = 2 * np.pi * detuning_hz * 0.5 * sz
    gamma_phi = 1.0 / T2 - 1.0 / (2.0 * T1)
    c_ops = [np.sqrt(1.0 / T1) * sm]
    if gamma_phi > 0:
        c_ops.append(np.sqrt(gamma_phi / 2.0) * sz)
    psi0 = (qutip.basis(2, 0) + qutip.basis(2, 1)).unit()
    result = qutip.mesolve(h, psi0, times, c_ops, e_ops=[sm])
    return np.abs(np.asarray(result.expect[0]))
