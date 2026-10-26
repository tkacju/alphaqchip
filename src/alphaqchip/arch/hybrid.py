"""Hybrid molecule-NV interfaces (architecture C): coupling, readout statistics and
temperature.

**Geometry.** An NV- at depth d below a (100) or (111) diamond surface, and a molecule on the
surface at lateral offset x. Point-dipole coupling:
- J = 52.04 MHz nm^3 (1 - 3 cos^2 theta) / r^3;
- theta is measured from the NV axis, which is also the field direction.

**Readout chains, each step tagged by its evidence:**
1. **Direct.** NV-DEER of the molecule's electron. Per cycle:
   - an NV echo with a molecule pi pulse;
   - a conditional phase 2 pi J tau;
   - optical NV readout.

   With NV contrast C and n photons per shot, the per-cycle single-shot SNR is about
   C sqrt(n)/sqrt(2). N cycles reach readout error eps when SNR sqrt(N) = sqrt(2) erfcinv(2 eps).
   The molecule's electron must not flip during the readout, so t_read << T1(molecule).
2. **Nuclear QND.** The molecule's electron state is mapped onto its own 14N/15N with a
   hyperfine-selective RF pulse. The nucleus is then read repeatedly through the electron, with
   the electron re-polarised from the NV each cycle. This needs t_read << T1(nucleus): unknown
   at room temperature.

**Photon budget.** Room-temperature NV readout: contrast 0.3 and 0.03-0.1 photons per shot
(typical confocal, solid immersion). The evidence base has the 2.76x-SQL spin-to-charge
conversion (Shields 2015), and Dréau 2013's 96 % nuclear readout in 120 ms at 6 us per
repetition.

**T1(T) of the molecule.**
- Measured: 174-273 us at room temperature and 0.34-1.19 s at 5 K.
- Above 20 K, 1/T1 ~ T^2.2 (Chen et al. 2026). From 5 to 20 K the direct process (T^1.3)
  takes over, scaled from the 5 K value. (Before 2026-10-12 the 5 K value was used up to
  20 K, which overstated T1 at 10-20 K by up to 6x; regression test in tests/test_arch.py.)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

from scipy.special import erfcinv

J0_HZ_NM3 = 52.04e6


def coupling(depth_nm: float, lateral_nm: float, axis_tilt_deg: float = 0.0) -> float:
    """|J| (Hz) between an NV at depth d and a molecule at lateral offset x on the surface.
    ``axis_tilt_deg``: angle between the NV axis and the surface normal (0 for (111), 54.7 for
    (100) diamond)."""
    r = math.hypot(depth_nm, lateral_nm)
    # angle between the separation vector and the NV axis (in the x-z plane)
    vx, vz = lateral_nm / r, depth_nm / r
    t = math.radians(axis_tilt_deg)
    cos_t = vx * math.sin(t) + vz * math.cos(t)
    return abs(J0_HZ_NM3 * (1.0 - 3.0 * cos_t * cos_t) / r**3)


def molecule_t1(temperature_k: float, t1_rt: float = 174e-6, t_rt: float = 295.0,
                exponent: float = 2.2, t1_5k: float = 0.34, low_exponent: float = 1.3) -> float:
    """T1 of N@C60-C9H8O, from the measured laws:
    - above 20 K, the Raman law 1/T1 ~ T^2.2, from the room-temperature value (lower end,
      174 us);
    - from 5 to 20 K, the direct process 1/T1 ~ T^1.3, from the measured 5 K value (lower
      end, 0.34 s);
    - at or below 5 K, the 5 K value.

    The two branches meet within 15 % at 20 K (56 vs 65 ms)."""
    if temperature_k <= 5.0:
        return t1_5k
    if temperature_k <= 20.0:
        return t1_5k * (5.0 / temperature_k) ** low_exponent
    return t1_rt * (t_rt / temperature_k) ** exponent


@dataclass(frozen=True)
class NVReadout:
    contrast: float = 0.3
    photons_per_shot: float = 0.05  # bright-state photons in the readout window
    t_optical: float = 2.0e-6  # laser readout + reset per cycle (s)


def cycles_for_error(eps: float, nv: NVReadout) -> float:
    snr1 = nv.contrast * math.sqrt(nv.photons_per_shot) / math.sqrt(2.0)
    need = math.sqrt(2.0) * float(erfcinv(2.0 * eps))
    return (need / snr1) ** 2


def direct_readout(temperature_k: float, depth_nm: float = 3.0, lateral_nm: float = 0.0,
                   eps_target: float = 0.01, nv: NVReadout | None = None) -> dict[str, Any]:
    """NV-DEER single-shot readout of the molecule's electron: time against T1(T)."""
    nv = nv or NVReadout()
    j = coupling(depth_nm, lateral_nm)
    tau = 1.0 / (4.0 * j)  # conditional phase pi/2 ... pi: echo half-time
    n = cycles_for_error(eps_target, nv)
    t_read = n * (2 * tau + nv.t_optical)
    t1 = molecule_t1(temperature_k)
    flip = 1.0 - math.exp(-t_read / t1)
    return {"T_K": temperature_k, "J_Hz": j, "cycles": n, "t_read_s": t_read,
            "molecule_T1_s": t1, "p_flip_during_readout": flip,
            "feasible": flip < eps_target, "eps_target": eps_target}


def nuclear_qnd_readout(temperature_k: float, depth_nm: float = 3.0, eps_target: float = 0.01,
                        t_polarise: float = 2e-6, t_map: float = 5e-6,
                        nuclear_t1: float | None = None, nv: NVReadout | None = None
                        ) -> dict[str, Any]:
    """Map onto the molecule's nitrogen nucleus, then read it N times through the electron
    (re-polarised from the NV each cycle). Needs nuclear T1 >> t_read. The nuclear T1 at room
    temperature is not measured: ``None`` returns the requirement."""
    nv = nv or NVReadout()
    j = coupling(depth_nm, 0.0)
    tau = 1.0 / (4.0 * j)
    n = cycles_for_error(eps_target, nv)
    t_cycle = t_polarise + 2 * tau + nv.t_optical + 0.2e-6  # + selective MW pi on the molecule
    t_read = t_map + n * t_cycle
    out: dict[str, Any] = {"T_K": temperature_k, "cycles": n, "t_read_s": t_read,
                           "required_nuclear_T1_s": t_read / eps_target}
    if nuclear_t1 is not None:
        out["feasible"] = t_read / nuclear_t1 < eps_target
    return out
