"""Raw-data format of E1 (schema ``e1-raw-1``) and its validation.

**A dataset** is a directory with two files.

``manifest.json`` describes the register, the timing and the frozen grids:

```
{"schema_version": "e1-raw-1",
 "dataset_id": "...",
 "criteria_sha256": "<hash of the criteria file in force>",
 "protocol": "flip" | "no_flip",
 "register": {"id": "...", "field_t": 0.5, "tilt_deg": 0.3, "dphi_deg": -120.0,
              "a_zz_hz": 6000.0, "a_perp_hz": 10900.0},
 "exposure_unit": {"t_mw_us": 1.0, "t_laser_us": 1.0, "t_wait_us": 0.5},
 "pilot": {"gamma_sq_per_rep": 1.37e-3},
 "grids": {"sq": [...], "zq": [...], "zz": [...]},
 "t2_phases_deg": {"bright": 240.0, "reference": 0.0},
 "notes": "..."}
```

``records.csv`` has one row per (run, setting), with shots and photon counts aggregated
over that setting within that run:

| column | meaning |
|---|---|
| run | index of one complete, interleaved sweep over all settings |
| order | position of the setting within its run (randomised per run) |
| time_s | start time of the setting, from the start of the dataset |
| register | register id (the main pair; optional control registers) |
| protocol | "flip" or "no_flip" |
| laser | "on" (readout exposure) or "off" (same timing, laser blanked) |
| echo | 1 if a global RF pi refocuses the nuclei at mid-exposure, else 0 |
| rf | "on", or "off" for the RF-off control (no nuclear preparation pulse) |
| sequence | zq_x (XX+YY), zq_y (XY-YX), sq (single nucleus), zz (Z_a Z_b), ref_bright, ref_dark |
| zq_phase_deg | ZQ phase set by Z_L before the exposure (0 if not used) |
| prep_phase_deg | phase of the preparation RF pi/2: 0, 90, 180 or 270 |
| receiver_sign | +1, or -1 when the mapping phase is inverted (sign control) |
| n_rep | number of exposure repetitions |
| shots | number of shots |
| counts | total photons detected over the shots |

Reference rows (``ref_bright``: m_s = 0; ``ref_dark``: m_s = -1 after an MW pi) are taken in
every run for every register. They convert counts to the electron population of that run,
which removes slow drifts of the count rate and the contrast.
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from dataclasses import asdict, dataclass, fields
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "e1-raw-1"
SEQUENCES = ("zq_x", "zq_y", "sq", "zz", "ref_bright", "ref_dark")
SIGNALS = ("zq_x", "zq_y", "sq", "zz")
PHASES = (0.0, 90.0, 180.0, 270.0)
GRID_OF = {"zq_x": "zq", "zq_y": "zq", "sq": "sq", "zz": "zz"}


@dataclass(frozen=True)
class Record:
    run: int
    order: int
    time_s: float
    register: str
    protocol: str
    laser: str
    echo: int
    rf: str
    sequence: str
    zq_phase_deg: float
    prep_phase_deg: float
    receiver_sign: int
    n_rep: int
    shots: int
    counts: int

    def setting(self) -> tuple[Any, ...]:
        """Everything that defines a setting except the run bookkeeping and the data."""
        return (self.register, self.protocol, self.laser, self.echo, self.rf, self.sequence,
                self.zq_phase_deg, self.prep_phase_deg, self.receiver_sign, self.n_rep)


COLUMNS = tuple(f.name for f in fields(Record))
_TYPES = {f.name: f.type for f in fields(Record)}


@dataclass(frozen=True)
class Dataset:
    manifest: dict[str, Any]
    records: tuple[Record, ...]


def _parse(name: str, text: str) -> Any:
    t = _TYPES[name]
    if t == "int":
        return int(float(text))
    if t == "float":
        return float(text)
    return text.strip()


def read(path: str | Path) -> Dataset:
    p = Path(path)
    manifest = json.loads((p / "manifest.json").read_text())
    with (p / "records.csv").open(newline="") as fh:
        reader = csv.DictReader(fh)
        missing = set(COLUMNS) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"records.csv lacks columns {sorted(missing)}")
        recs = tuple(Record(**{c: _parse(c, row[c]) for c in COLUMNS}) for row in reader)
    return Dataset(manifest, recs)


def write(ds: Dataset, path: str | Path) -> None:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    (p / "manifest.json").write_text(json.dumps(ds.manifest, indent=1, sort_keys=True) + "\n")
    with (p / "records.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in ds.records:
            w.writerow(asdict(r))


def validate(ds: Dataset) -> list[str]:
    """Errors that make the dataset unusable for the pre-registered analysis."""
    err: list[str] = []
    m = ds.manifest
    if m.get("schema_version") != SCHEMA_VERSION:
        err.append(f"schema_version {m.get('schema_version')!r} != {SCHEMA_VERSION!r}")
    for key in ("dataset_id", "criteria_sha256", "protocol", "register", "exposure_unit",
                "grids"):
        if key not in m:
            err.append(f"manifest lacks {key!r}")
    if err:
        return err
    if m["protocol"] not in ("flip", "no_flip"):
        err.append(f"protocol {m['protocol']!r} is not flip or no_flip")
    for key in ("t_mw_us", "t_laser_us", "t_wait_us"):
        if key not in m["exposure_unit"]:
            err.append(f"exposure_unit lacks {key!r}")
    grids = m["grids"]
    for g in ("sq", "zq", "zz", "zq_t1_max"):
        if not grids.get(g):
            err.append(f"grid {g!r} missing")
    for g in ("sq", "zq"):
        if 0 not in grids.get(g, [0]):
            err.append(f"grid {g!r} lacks n_rep = 0 (the normalisation point)")
    if not ds.records:
        return [*err, "no records"]
    for i, r in enumerate(ds.records):
        where = f"row {i + 2}"
        if r.sequence not in SEQUENCES:
            err.append(f"{where}: sequence {r.sequence!r}")
        if r.protocol != m["protocol"]:
            err.append(f"{where}: protocol {r.protocol!r} differs from the manifest")
        if r.laser not in ("on", "off"):
            err.append(f"{where}: laser {r.laser!r}")
        if r.rf not in ("on", "off"):
            err.append(f"{where}: rf {r.rf!r}")
        if r.echo not in (0, 1):
            err.append(f"{where}: echo {r.echo}")
        if r.receiver_sign not in (1, -1):
            err.append(f"{where}: receiver_sign {r.receiver_sign}")
        if r.shots <= 0 or r.counts < 0 or r.n_rep < 0:
            err.append(f"{where}: shots, counts and n_rep must be positive")
        if r.sequence in SIGNALS:
            if r.prep_phase_deg not in PHASES:
                err.append(f"{where}: prep_phase_deg {r.prep_phase_deg} not in {PHASES}")
            if r.n_rep not in grids.get(GRID_OF[r.sequence], ()):
                err.append(f"{where}: n_rep {r.n_rep} not in the frozen {GRID_OF[r.sequence]}"
                           " grid")
    # references in every run, for every register
    refs: dict[tuple[int, str], set[str]] = defaultdict(set)
    regs: dict[int, set[str]] = defaultdict(set)
    for r in ds.records:
        regs[r.run].add(r.register)
        if r.sequence.startswith("ref_"):
            refs[(r.run, r.register)].add(r.sequence)
    for run, rs in regs.items():
        for reg in rs:
            if refs[(run, reg)] != {"ref_bright", "ref_dark"}:
                err.append(f"run {run}, register {reg}: bright and dark references required")
    # complete phase cycles
    cycles: dict[tuple[Any, ...], set[float]] = defaultdict(set)
    for r in ds.records:
        if r.sequence in SIGNALS:
            ck = (r.run, *r.setting()[:7], r.receiver_sign, r.n_rep)
            cycles[ck].add(r.prep_phase_deg)
    for ck, ph in cycles.items():
        if ph != set(PHASES):
            err.append(f"incomplete phase cycle {ck}: {sorted(ph)}")
    return err


def warnings(ds: Dataset) -> list[str]:
    """Departures from the protocol that do not stop the analysis but must be reported."""
    out: list[str] = []
    by_run: dict[int, set[tuple[Any, ...]]] = defaultdict(set)
    orders: dict[int, list[tuple[int, tuple[Any, ...]]]] = defaultdict(list)
    for r in ds.records:
        by_run[r.run].add(r.setting())
        orders[r.run].append((r.order, r.setting()))
    sets = list(by_run.values())
    if any(s != sets[0] for s in sets):
        out.append("runs do not all contain the same settings (incomplete interleaving)")
    seqs = [tuple(s for _, s in sorted(o)) for o in orders.values()]
    if len(seqs) > 2 and len(set(seqs)) == 1:
        out.append("the setting order is identical in every run (not randomised)")
    return out
