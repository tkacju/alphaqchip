"""Synthetic E1 datasets: for testing the pipeline, planning shots and training the analyst.

**A design** fixes the settings of every run:
- T1 rates: ZQ (``zq_x``, ``zq_y``) and SQ, echo on, laser on and off, on the frozen grids;
- T2: ZZ at the bright and reference ZQ phases, echo off, laser on;
- the control at n = 0: the RF-off ZQ correlator;
- bright and dark references.

Every setting is phase-cycled over four preparation phases. Every ZQ and ZZ setting (and the
control) is also measured with both receiver signs. Each run visits all settings in a fresh
random order.

The data are synthetic and labelled so in the manifest; they are never experimental data.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np

from e1_analysis.model import Readout, Truth, expected_e, sample_counts
from e1_analysis.schema import PHASES, SCHEMA_VERSION, Dataset, Record

X_GRID = (0.0, 0.2, 0.4, 0.8, 1.6)
ZQ_EXTRA = (3.2, 6.4)


def grids_from_pilot(gamma_sq_pilot: float, r_threshold: float = 0.1,
                     x: tuple[float, ...] = X_GRID, zq_extra: tuple[float, ...] = ZQ_EXTRA,
                     n_zz: int = 20_000) -> dict[str, list[int]]:
    """The pre-registered grid rule:
    - SQ is sampled at gamma_sq n = x;
    - ZQ is sampled at r_threshold gamma_sq n = x, plus the extensions. A ZQ coherence
      decaying at the threshold ratio then covers the same dynamic range as SQ. ZQ is also
      sampled at the SQ exposures, so an unprotected ZQ decays inside the grid;
    - T1 fits ZQ only up to ``zq_t1_max`` (x <= max(x)), where its curvature is negligible.
      T3 uses the whole ZQ grid.

    n is rounded to an even number, so the echo pulse sits at the exact time midpoint."""

    def even(v: float) -> int:
        return 2 * round(v / 2)

    sq = sorted({even(v / gamma_sq_pilot) for v in x})
    # ZQ also at the SQ exposures: an unprotected ZQ (R ~ 1-2) then decays within the grid
    zq = sorted({*sq, *(even(v / (r_threshold * gamma_sq_pilot)) for v in (*x, *zq_extra))})
    zq_t1_max = even(max(x) / (r_threshold * gamma_sq_pilot))
    return {"sq": sq, "zq": zq, "zq_t1_max": [zq_t1_max], "zz": [0, n_zz]}


@dataclass(frozen=True)
class Design:
    protocol: str = "flip"
    register: str = "pair_main"
    grids: dict[str, list[int]] = field(default_factory=lambda: grids_from_pilot(1.37e-3))
    t1_zq_phase: float = 0.0
    t2_phases: tuple[float, float] = (240.0, 0.0)  # (bright, reference)
    #: the averaged-readout plan of ``python -m e1_analysis power`` (flip, P >= 0.9 for T1-T3)
    shots_per_row: dict[str, int] = field(default_factory=lambda: {
        "zq": 1_800, "sq": 42_300, "zz": 45_500, "control": 174_300, "ref": 28_400})
    runs: int = 20
    laser_off: bool = True
    controls: bool = True
    t_rep_us: float = 2.5  # MW slot 1 us + laser 1 us + wait 0.5 us
    gamma_sq_pilot: float = 1.37e-3

    def settings(self) -> list[tuple[str, str, int, str, float, int, int, str]]:
        """(sequence, laser, echo, rf, zq_phase, receiver_sign, n_rep, shots key)."""
        out: list[tuple[str, str, int, str, float, int, int, str]] = []
        lasers = ("on", "off") if self.laser_off else ("on",)
        for laser in lasers:
            for n in self.grids["zq"]:
                for seq in ("zq_x", "zq_y"):
                    for sign in (1, -1):
                        out.append((seq, laser, 1, "on", self.t1_zq_phase, sign, n, "zq"))
            for n in self.grids["sq"]:
                out.append(("sq", laser, 1, "on", 0.0, 1, n, "sq"))
        for ph in self.t2_phases:
            for n in self.grids["zz"]:
                for sign in (1, -1):
                    out.append(("zz", "on", 0, "on", ph, sign, n, "zz"))
        if self.controls:
            for sign in (1, -1):
                out.append(("zq_x", "on", 1, "off", self.t1_zq_phase, sign, 0, "control"))
        return out


def simulate(design: Design, truth: Truth, readout: Readout | None = None, seed: int = 1,
             criteria_sha256: str = "unregistered", drift: float = 0.0,
             dataset_id: str = "synthetic") -> Dataset:
    """``drift``: relative change of the count rate from the first to the last run."""
    ro = readout or Readout()
    rng = np.random.default_rng(seed)
    recs: list[Record] = []
    settings = design.settings()
    t = 0.0
    for run in range(design.runs):
        scale = 1.0 + drift * run / max(design.runs - 1, 1)
        rows: list[tuple[str, str, int, str, float, int, int, str, float]] = []
        for seq, laser, echo, rf, zph, sign, n, key in settings:
            for ph in PHASES:
                rows.append((seq, laser, echo, rf, zph, sign, n, key, ph))
        rows.append(("ref_bright", "on", 0, "on", 0.0, 1, 0, "ref", 0.0))
        rows.append(("ref_dark", "on", 0, "on", 0.0, 1, 0, "ref", 0.0))
        order = rng.permutation(len(rows))
        for pos, k in enumerate(order):
            seq, laser, echo, rf, zph, sign, n, key, ph = rows[k]
            shots = design.shots_per_row[key]
            e = expected_e(truth, seq, ph, sign, n, laser=laser, rf=rf, zq_phase_deg=zph)
            counts = sample_counts(e, shots, ro, rng, scale)
            recs.append(Record(run, pos, round(t, 3), design.register, design.protocol, laser,
                               echo, rf, seq, zph, ph, sign, n, shots, counts))
            t += shots * (n * design.t_rep_us + ro.t_overhead_us) * 1e-6
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "dataset_id": dataset_id,
        "synthetic": True,
        "criteria_sha256": criteria_sha256,
        "protocol": design.protocol,
        "register": {"id": design.register, "field_t": 0.5, "tilt_deg": 0.3,
                     "dphi_deg": -120.0, "a_zz_hz": 6035.0, "a_perp_hz": 10862.0},
        "exposure_unit": {"t_mw_us": 1.0, "t_laser_us": 1.0, "t_wait_us": 0.5},
        "pilot": {"gamma_sq_per_rep": design.gamma_sq_pilot},
        "grids": design.grids,
        "t1_zq_phase_deg": design.t1_zq_phase,
        "t2_phases_deg": {"bright": design.t2_phases[0], "reference": design.t2_phases[1]},
        "t2_expected_sign": 1,
        "notes": f"synthetic data (seed {seed}); not experimental",
    }
    return Dataset(manifest, tuple(recs))


def scenario(name: str) -> Truth:
    """Named truths:
    - ``protected``: the model prediction;
    - ``unprotected``: uncorrelated dephasing, ZQ decays at the sum of two SQ rates;
    - ``background``: a receiver-independent offset, cancelled by receiver alternation;
    - ``spurious``: an unprotected pair plus a receiver-following signal that needs no RF.
      It mimics a protected coherence, and the RF-off control (G1) must block it;
    - ``intrinsic``: dark dephasing comparable to the back-action, separated by laser off."""
    base = Truth()
    unprotected = replace(base, gamma_zq_on=2 * base.gamma_sq_on,
                          gamma_zq_off=2 * base.gamma_sq_off,
                          zz_inf={0.0: -0.12, 120.0: -0.12, 240.0: -0.12})
    if name == "protected":
        return base
    if name == "unprotected":
        return unprotected
    if name == "background":
        return replace(base, background=0.08)
    if name == "spurious":
        return replace(unprotected, spurious=0.25)
    if name == "intrinsic":
        return replace(base, gamma_zq_off=1.0e-5, gamma_zq_on=1.0e-5 + base.gamma_zq_on)
    raise ValueError(name)


def default_design_for(protocol: str, gamma_sq_pilot: float) -> Design:
    return Design(protocol=protocol, grids=grids_from_pilot(gamma_sq_pilot),
                  gamma_sq_pilot=gamma_sq_pilot)
