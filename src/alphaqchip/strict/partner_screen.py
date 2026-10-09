"""Screen room-temperature spin systems against the partner spec of the N@C60 cell.

The spec comes from strict runs of the leading cell design (N@C60 processor, partner below
the molecule that initialises it through a swap; ``scripts/nc60_partner_targets.py``):

==  ==============================================================================
C1  T1 >= 50 us (measured 15N detuning between molecules; 18 us with a gradient)
C2  Hahn-echo T2 >= 2 us at the operating field (1 us with a gradient)
C3  initialisation error <= 2 % in <= 0.2 us (the partner is pumped twice per round)
C4  placement within ~2.7 nm of the molecule with its coherence intact
C5  detuning from the N@C60 line >= 10 J at a distance <= C4 (secular CZ)
==  ==============================================================================

C4 is set by the distance sweep (a partner with T1 = 200 us, T2 = 5 us stays above
threshold up to 2.7 nm). Every check is pass, fail or unknown; unknown is never filled in.
A transient partner (photoexcited triplet, radical pair, multiexciton) decays to a spinless
state after use: C1 does not apply to it (no partner flips after decay), but its
polarisation at birth must meet C3.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import numpy as np
import yaml
from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.core.estimate import Estimate, estimate_context
from alphaqchip.device.coupling import dipolar_coupling_ee
from alphaqchip.spin.hamiltonian import MU_B_OVER_H
from alphaqchip.strict.nc60 import (
    NO_SOURCE,
    GeometryData,
    PartnerData,
    partner_qubits,
    qubit_frequency_hz,
)

ROOT = Path(__file__).resolve().parents[3]
CANDIDATES_PATH = ROOT / "configs" / "strict" / "partner_candidates.yaml"
SPEC_SOURCE = "strict runs of 2026-10-09: results/nc60_partner_targets (targets.md, distance.md)"

Placement = Literal["molecular", "layer", "surface", "bulk"]
Status = Literal["pass", "fail", "unknown", "n/a"]


class PartnerCandidate(BaseModel):
    model_config = ConfigDict(frozen=True, extra="forbid")

    label: str
    family: str
    host: str
    spin: float
    g_iso: Estimate | None = None
    zfs_D: Estimate | None = None
    zfs_E: Estimate | None = None
    zfs_axis: Literal["normal", "in_plane"] = "normal"
    line_shift: Estimate | None = None
    hyperfine: Estimate | None = None
    nuclear_spin: float | None = None
    T1: Estimate | None = None
    T2_hahn: Estimate | None = None
    T2_DD: Estimate | None = None
    T2_star: Estimate | None = None
    depth: Estimate | None = None
    surface_layer: Estimate | None = None
    init_error: Estimate | None = None
    init_time: Estimate | None = None
    placement: Placement
    evidence: Literal["full_text", "abstract", "review"]
    peer_reviewed: bool
    transient: bool = Field(default=False, description="decays to a spinless state after use")
    references: list[str] = Field(default_factory=list)
    notes: str = ""


def load_candidates(path: str | Path = CANDIDATES_PATH) -> dict[str, PartnerCandidate]:
    raw = yaml.safe_load(Path(path).read_text())["candidates"]
    ctx = estimate_context(NO_SOURCE)
    return {k: PartnerCandidate.model_validate(v, context=ctx) for k, v in raw.items()}


@dataclass(frozen=True)
class Spec:
    t1_min_s: float = 50e-6
    t1_min_gradient_s: float = 18e-6
    t2_min_s: float = 2e-6
    t2_min_gradient_s: float = 1e-6
    init_error_max: float = 0.02
    init_time_max_s: float = 0.2e-6
    distance_max_nm: float = 2.7
    selectivity: float = 10.0
    field_T: float = 0.35
    molecule_g: float = 2.0020991  # 15N@C60 (library)
    molecule_standoff_nm: float = 0.655  # C60 centre above a flat surface (library, mp-667273)


@dataclass(frozen=True)
class Check:
    criterion: str
    status: Status
    factor: float | None  # >= 1 meets the target (measured / required, or required / measured)
    note: str


def _ratio(have: float, need: float) -> float:
    return have / need if need > 0 else math.inf


def detuning_hz(cand: PartnerCandidate, spec: Spec) -> tuple[float | None, float]:
    """Smallest frequency difference between a partner line and the N@C60 line, and the
    partner's <Sz> change between its qubit states (1 unless the spin Hamiltonian mixes)."""
    if cand.g_iso is None:
        return None, 1.0
    g, field = cand.g_iso.value, spec.field_T
    f_e = qubit_frequency_hz(0.5, spec.molecule_g, 0.0, field)
    if cand.spin == 1.0 and cand.zfs_D is not None:
        partner = PartnerData(
            label=cand.label,
            substrate=cand.host,
            spin=1.0,
            g_iso=cand.g_iso,
            zfs_D=cand.zfs_D,
            zfs_E=cand.zfs_E,
            zfs_axis=cand.zfs_axis,
            geometry=GeometryData(kind="distance", min_nm=0.5, max_nm=5.0),
        )
        qubits = partner_qubits(partner, field)
        q = min(qubits, key=lambda q: abs(q.frequency_hz - f_e))
        return abs(q.frequency_hz - f_e), abs(q.delta_s[2])
    if cand.spin == 1.5 and cand.zfs_D is not None:
        return abs(qubit_frequency_hz(1.5, g, cand.zfs_D.magnitude("Hz"), field) - f_e), 1.0
    if cand.spin != 0.5:
        return None, 1.0
    f_p = g * MU_B_OVER_H * field
    if cand.line_shift is not None:
        shift = abs(cand.line_shift.magnitude("Hz"))
        return min(abs(f_p + shift - f_e), abs(f_p - shift - f_e)), 1.0
    if cand.hyperfine is not None and cand.nuclear_spin is not None:
        a = cand.hyperfine.magnitude("Hz")
        m = np.arange(-cand.nuclear_spin, cand.nuclear_spin + 1.0)
        return float(np.min(np.abs(f_p + a * m - f_e))), 1.0
    return abs(f_p - f_e), 1.0


def min_distance_nm(cand: PartnerCandidate, spec: Spec) -> float | None:
    """Smallest partner-molecule distance at which the secular rule holds: the dipolar
    coupling (field along the line) must stay below detuning / selectivity."""
    det, dsz = detuning_hz(cand, spec)
    if det is None or cand.g_iso is None:
        return None
    if det <= 0:
        return math.inf
    j_1nm = abs(float(dipolar_coupling_ee(1e-9, cand.g_iso.value, spec.molecule_g, 0.0))) * dsz
    return float((j_1nm * spec.selectivity / det) ** (1.0 / 3.0))


def screen(cand: PartnerCandidate, spec: Spec | None = None) -> list[Check]:
    spec = spec or Spec()
    checks: list[Check] = []

    # C1: partner T1 (telegraph dephasing of the molecule)
    if cand.transient:
        checks.append(Check("C1 T1", "n/a", None, "transient: no partner flips after it decays"))
    elif cand.T1 is None:
        checks.append(Check("C1 T1", "unknown", None, "not reported at room temperature"))
    else:
        t1 = cand.T1.magnitude("s")
        f = _ratio(t1, spec.t1_min_s)
        fg = _ratio(t1, spec.t1_min_gradient_s)
        checks.append(
            Check(
                "C1 T1",
                "pass" if f >= 1 else "fail",
                f,
                f"{t1 * 1e6:.3g} us; with a gradient {'passes' if fg >= 1 else 'fails'} "
                f"(x{fg:.2g})",
            )
        )

    # C2: Hahn-echo T2 (gates and swaps); T2* alone is a lower bound on it
    t2, which = None, "Hahn"
    if cand.T2_hahn is not None:
        t2 = cand.T2_hahn.magnitude("s")
    elif cand.T2_DD is not None:
        t2, which = cand.T2_DD.magnitude("s"), "DD only (optimistic)"
    elif cand.T2_star is not None:
        t2, which = cand.T2_star.magnitude("s"), "T2* only (the echo T2 is longer)"
    if t2 is None:
        checks.append(Check("C2 T2", "unknown", None, "not reported at room temperature"))
    else:
        f = _ratio(t2, spec.t2_min_s)
        fg = _ratio(t2, spec.t2_min_gradient_s)
        lower_bound = cand.T2_hahn is None and cand.T2_DD is None
        status: Status = "pass" if f >= 1 else ("unknown" if lower_bound else "fail")
        checks.append(
            Check(
                "C2 T2",
                status,
                f,
                f"{t2 * 1e6:.3g} us ({which}); with a gradient "
                f"{'passes' if fg >= 1 else 'fails'} (x{fg:.2g})",
            )
        )

    # C3: initialisation error and time
    err = None if cand.init_error is None else cand.init_error.value
    dur = None if cand.init_time is None else cand.init_time.magnitude("s")
    parts = []
    factors = []
    if err is not None:
        factors.append(_ratio(spec.init_error_max, err) if err > 0 else math.inf)
        parts.append(f"error {err:.3g}")
    if dur is not None:
        factors.append(_ratio(spec.init_time_max_s, dur) if dur > 0 else math.inf)
        parts.append(f"time {dur * 1e6:.3g} us")
    if factors and min(factors) < 1:
        checks.append(Check("C3 init", "fail", min(factors), ", ".join(parts)))
    elif err is not None and dur is not None:
        checks.append(Check("C3 init", "pass", min(factors), ", ".join(parts)))
    else:
        missing = [n for n, v in (("error", err), ("time", dur)) if v is None]
        checks.append(
            Check(
                "C3 init",
                "unknown",
                min(factors) if factors else None,
                (", ".join(parts) + "; " if parts else "")
                + f"{' and '.join(missing)} not reported",
            )
        )

    # C4: placement next to a molecule with coherence intact
    if cand.placement == "molecular":
        checks.append(Check("C4 placement", "pass", None, "molecular contact (~1 nm)"))
    elif cand.placement == "layer":
        checks.append(
            Check("C4 placement", "pass", None, "top hBN/2D layers by design (not demonstrated)")
        )
    elif cand.placement == "surface" and cand.depth is not None:
        layer = 0.0 if cand.surface_layer is None else cand.surface_layer.magnitude("nm")
        r = cand.depth.magnitude("nm") + layer + spec.molecule_standoff_nm
        f = _ratio(spec.distance_max_nm, r)
        checks.append(
            Check(
                "C4 placement",
                "pass" if f >= 1 else "fail",
                f,
                f"{cand.depth.magnitude('nm'):g} nm deep + {layer:g} nm passivation + "
                f"{spec.molecule_standoff_nm:g} nm standoff = {r:.2f} nm",
            )
        )
    else:
        checks.append(
            Check(
                "C4 placement",
                "fail",
                None,
                f"coherence measured deep in the bulk; none within {spec.distance_max_nm:g} nm "
                "of a surface",
            )
        )

    # C5: detuning from the N@C60 line at a distance the spec allows
    r_min = min_distance_nm(cand, spec)
    det, _ = detuning_hz(cand, spec)
    if r_min is None or det is None:
        checks.append(Check("C5 detuning", "unknown", None, "g or spin Hamiltonian not reported"))
    else:
        f = _ratio(spec.distance_max_nm, r_min)
        checks.append(
            Check(
                "C5 detuning",
                "pass" if f >= 1 else "fail",
                f,
                f"{det / 1e6:.4g} MHz at {spec.field_T:g} T: secular from {r_min:.2g} nm",
            )
        )
    return checks


def summary(checks: list[Check]) -> dict[str, int]:
    out = {"pass": 0, "fail": 0, "unknown": 0, "n/a": 0}
    for c in checks:
        out[c.status] += 1
    return out


def rank_key(checks: list[Check]) -> tuple[int, int, int, float]:
    """Most verified passes first (an unknown is never counted as a pass), then fewest
    failures, fewest unknowns, and the mildest worst failure."""
    s = summary(checks)
    worst = min((c.factor for c in checks if c.status == "fail" and c.factor), default=1.0)
    return (-s["pass"], s["fail"], s["unknown"], -math.log10(max(worst, 1e-12)))
