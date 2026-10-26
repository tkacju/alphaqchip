"""Temperature dependence of the NV⁻ ground-state spin-lattice relaxation (250-330 K and
beyond).

Fitted model of Cambria et al., Phys. Rev. Lett. 130, 256903 (2023), arXiv:2209.14446
(Eqs. 4-5 and Tables S1-S2, read from the full text 2026-10-11):

    Omega(T) = A1 n1 (n1 + 1) + A2 n2 (n2 + 1) + A3
    gamma(T) = B1 n1 (n1 + 1) + B2 n2 (n2 + 1) + B3
    n_i = 1 / (exp(Delta_i / k T) - 1)

**Rates.** Omega drives |0> <-> |+-1>; gamma drives |-1> <-> |+1>; T1 = 1/(3 Omega).

**Parameters.** The phonon-limited part is the same for both samples. The constants matter only
below about 125 K (sample A values used here).

**Checks.** At 295 K the model gives Omega = 58 s^-1 (T1 = 5.7 ms) and gamma/Omega = 2.2. That
agrees with the measured T1 = 6 ms (Jarmola 2012) and gamma ~ 2 Omega (Cambria 2023, text).
Values from the fit carry provenance "computed (fit to measured data)".
"""

from __future__ import annotations

import math

K_B_MEV = 8.617333262e-2  # meV / K
#: (value, 1-sigma) from Table S1 (s^-1, meV) and Table S2 sample A (s^-1)
A1, A1_ERR = 0.58e3, 0.08e3
B1, B1_ERR = 1.51e3, 0.17e3
DELTA1, DELTA1_ERR = 68.2, 1.7
A2, A2_ERR = 9e3, 2e3
B2, B2_ERR = 4.8e3, 1.4e3
DELTA2, DELTA2_ERR = 167.0, 12.0
A3, B3 = 0.013, 0.06


def _occ(delta_mev: float, t_k: float) -> float:
    n = 1.0 / math.expm1(delta_mev / (K_B_MEV * t_k))
    return n * (n + 1.0)


def omega(t_k: float) -> float:
    """Single-quantum relaxation rate Omega (s^-1)."""
    return A1 * _occ(DELTA1, t_k) + A2 * _occ(DELTA2, t_k) + A3


def gamma(t_k: float) -> float:
    """Double-quantum relaxation rate gamma (s^-1)."""
    return B1 * _occ(DELTA1, t_k) + B2 * _occ(DELTA2, t_k) + B3


def t1(t_k: float) -> float:
    """T1 = 1 / (3 Omega) (s)."""
    return 1.0 / (3.0 * omega(t_k))
