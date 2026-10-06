"""Bath-limited coherence from a database structure: cluster-correlation expansion (CCE).

The host structure comes from a database record (Materials Project, COD, ...), the
isotope fractions from the IUPAC table or a design choice. PyCCE (Onizhuk & Galli,
arXiv:2107.05843; the method behind Kanai et al., PNAS 119, e2121808119 (2022), for
over 12,000 hosts) computes the Hahn-echo coherence of a central electron spin
coupled to the nuclear-spin bath through point-dipole hyperfine interactions, with
dipolar bath-bath couplings, at CCE order 2 by default. The result is the
*nuclear-bath-limited* T2: an upper bound on a measured T2, which spin-lattice
relaxation, paramagnetic impurities or instantaneous diffusion shorten. Ratios of
measured to computed T2 replace the toy ``bath_limited_fraction`` of
``SpinBathSensitivity``, and runs at several isotope fractions give its exponent.

PyCCE 1.1.1 predates NumPy 2, SciPy 1.12 and pandas 3, so it runs in its own pinned
environment (``make install-cce`` creates ``.venv-cce``) as a worker process
(``_cce_worker.py``, no alphaqchip imports). This module writes the spec, runs the
worker with that interpreter (``$ALPHAQCHIP_CCE_PYTHON`` or ``.venv-cce`` in the
repository) and caches results by spec hash.

Conventions: the time is the total echo time 2 tau; T2 is where the
ensemble-averaged coherence |L| falls to 1/e; positions in angstrom.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]

WORKER = Path(__file__).with_name("_cce_worker.py")
WORKER_VERSION = 1
PYTHON_ENV = "ALPHAQCHIP_CCE_PYTHON"
REPO_ROOT = Path(__file__).resolve().parents[3]


Triple = tuple[float, float, float]


def triples(rows: Any) -> tuple[Triple, ...]:
    """Rows of three numbers as a tuple of float triples."""
    return tuple((float(r[0]), float(r[1]), float(r[2])) for r in rows)


class CceUnavailableError(RuntimeError):
    """The pinned PyCCE environment is missing (run ``make install-cce``)."""


@dataclass(frozen=True)
class Structure:
    """A periodic structure from a database record, with its provenance."""

    cell: tuple[Triple, ...]  # angstrom, rows are lattice vectors
    symbols: tuple[str, ...]
    positions: tuple[Triple, ...]  # angstrom, Cartesian
    source: dict[str, str] = field(default_factory=dict)

    @classmethod
    def load(cls, path: str | Path) -> Structure:
        raw = json.loads(Path(path).read_text())
        return cls(
            cell=triples(raw["cell"]),
            symbols=tuple(raw["symbols"]),
            positions=triples(raw["positions"]),
            source=dict(raw.get("source", {})),
        )

    def to_json(self) -> dict[str, Any]:
        return {
            "cell": [list(r) for r in self.cell],
            "symbols": list(self.symbols),
            "positions": [list(p) for p in self.positions],
            "source": self.source,
        }

    def save(self, path: str | Path) -> Path:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(self.to_json(), indent=1) + "\n")
        return out

    @property
    def cell_array(self) -> FloatArray:
        return np.asarray(self.cell, dtype=float)

    @property
    def positions_array(self) -> FloatArray:
        return np.asarray(self.positions, dtype=float)

    def _min_image(self, displacement: FloatArray) -> FloatArray:
        cell = self.cell_array
        frac = np.linalg.solve(cell.T, displacement.T).T
        return (frac - np.round(frac)) @ cell

    def unwrapped_molecule(self, bond: float = 1.8) -> FloatArray:
        """Positions of a molecule that the periodic cell cuts (one molecule per cell),
        unwrapped by walking bonds (shorter than ``bond`` angstrom). Minimum images are
        taken for bonds only, so molecules wider than half the cell are handled."""
        pos = self.positions_array
        n = len(pos)
        unwrapped = np.full_like(pos, np.nan)
        unwrapped[0] = pos[0]
        stack, seen = [0], {0}
        while stack:
            i = stack.pop()
            steps = self._min_image(pos - pos[i])
            for j in np.nonzero(np.linalg.norm(steps, axis=1) < bond)[0]:
                if int(j) not in seen:
                    seen.add(int(j))
                    unwrapped[j] = unwrapped[i] + steps[j]
                    stack.append(int(j))
        if len(seen) != n:
            raise ValueError(f"atoms are not one bonded molecule ({len(seen)} of {n} reached)")
        return unwrapped

    def molecule_center(self) -> FloatArray:
        """Centre of the molecule of a one-molecule cell (see :meth:`unwrapped_molecule`)."""
        return self.unwrapped_molecule().mean(axis=0)

    def shifted(self, origin: FloatArray) -> Structure:
        """The same crystal with ``origin`` moved to (0, 0, 0), atoms wrapped into the cell."""
        cell = self.cell_array
        frac = np.linalg.solve(cell.T, (self.positions_array - origin).T).T % 1.0
        pos = frac @ cell
        return Structure(
            cell=self.cell,
            symbols=self.symbols,
            positions=triples(pos),
            source={**self.source, "shifted_origin_angstrom": json.dumps(list(map(float, origin)))},
        )


@dataclass(frozen=True)
class CentralSpin:
    """Electron spin whose qubit coherence is computed. ``alpha`` and ``beta`` are the
    qubit states as vectors in the Sz basis, ordered from +S to -S."""

    spin: float
    g: float
    alpha: tuple[float, ...]
    beta: tuple[float, ...]
    position: tuple[float, float, float] = (0.0, 0.0, 0.0)  # angstrom
    D_hz: float = 0.0
    label: str = ""


@dataclass(frozen=True)
class CceSpec:
    structure: Structure
    center: CentralSpin
    isotopes: dict[str, dict[str, float]]  # element -> {isotope (e.g. '13C'): fraction}
    field_gauss: tuple[float, float, float]
    times_ms: tuple[float, ...]
    seeds: tuple[int, ...] = (1, 2, 3, 4, 5)
    order: int = 2
    r_bath: float = 40.0  # angstrom: bath spins within this distance of the centre
    r_dipole: float = 8.0  # angstrom: pairs within this distance form clusters
    supercell: float = 200.0  # angstrom: linear size of the generated bath
    remove: tuple[tuple[str, tuple[float, float, float]], ...] = ()  # (symbol, fractional site)
    zdir: tuple[float, float, float] | None = None
    pulses: int = 1  # 1: Hahn echo

    def worker_json(self) -> dict[str, Any]:
        center = asdict(self.center)
        center["D_khz"] = center.pop("D_hz") / 1e3
        return {
            "worker_version": WORKER_VERSION,
            "structure": self.structure.to_json(),
            "center": center,
            "isotopes": self.isotopes,
            "field_gauss": list(self.field_gauss),
            "times_ms": list(self.times_ms),
            "seeds": list(self.seeds),
            "order": self.order,
            "r_bath": self.r_bath,
            "r_dipole": self.r_dipole,
            "supercell": self.supercell,
            "remove": [[s, list(p)] for s, p in self.remove],
            "zdir": None if self.zdir is None else list(self.zdir),
            "pulses": self.pulses,
        }

    def key(self) -> str:
        payload = json.dumps(self.worker_json(), sort_keys=True).encode()
        return hashlib.sha256(payload).hexdigest()[:20]


@dataclass(frozen=True)
class CceResult:
    spec_key: str
    times_ms: FloatArray
    coherence: FloatArray  # (n_seeds, n_times), |L|
    bath_sizes: tuple[int, ...]
    versions: dict[str, str]

    @property
    def mean(self) -> FloatArray:
        return self.coherence.mean(axis=0)

    @staticmethod
    def _crossing(times: FloatArray, curve: FloatArray, level: float) -> float:
        below = np.nonzero(curve < level)[0]
        if below.size == 0:
            return float("nan")
        i = int(below[0])
        if i == 0:
            return float(times[0])
        t0, t1, c0, c1 = times[i - 1], times[i], curve[i - 1], curve[i]
        return float(t0 + (c0 - level) * (t1 - t0) / (c0 - c1))

    def t2_ms(self) -> float:
        """Total echo time at which the ensemble-averaged coherence falls to 1/e (ms)."""
        return self._crossing(self.times_ms, self.mean, float(np.exp(-1.0)))

    def t2_per_seed_ms(self) -> FloatArray:
        level = float(np.exp(-1.0))
        return np.asarray([self._crossing(self.times_ms, c, level) for c in self.coherence])

    def stretched_fit(self) -> tuple[float, float]:
        """Fit of the mean curve to exp(-(t / T2)^n) on 0.05 < |L| < 0.95: (T2 ms, n)."""
        mean = self.mean
        ok = (mean > 0.05) & (mean < 0.95) & (self.times_ms > 0)
        if ok.sum() < 3:
            return float("nan"), float("nan")
        x = np.log(self.times_ms[ok])
        y = np.log(-np.log(mean[ok]))
        n, intercept = np.polyfit(x, y, 1)
        return float(np.exp(-intercept / n)), float(n)

    def summary(self) -> dict[str, Any]:
        per_seed = self.t2_per_seed_ms()
        t2_fit, n = self.stretched_fit()
        return {
            "spec_key": self.spec_key,
            "T2_ms": self.t2_ms(),
            "T2_seed_mean_ms": float(np.nanmean(per_seed)) if np.isfinite(per_seed).any() else None,
            "T2_seed_std_ms": float(np.nanstd(per_seed)) if np.isfinite(per_seed).any() else None,
            "stretched_T2_ms": t2_fit,
            "stretched_n": n,
            "seeds": len(self.coherence),
            "bath_sizes": list(self.bath_sizes),
            "versions": self.versions,
        }


def find_python(python: str | None = None) -> str:
    """Interpreter of the pinned PyCCE environment."""
    repo_env = str(REPO_ROOT / ".venv-cce" / "bin" / "python")
    candidates = [python, os.environ.get(PYTHON_ENV), repo_env]
    for cand in candidates:
        if cand and Path(cand).is_file():
            return cand
    raise CceUnavailableError(
        f"PyCCE environment not found: run `make install-cce` or set {PYTHON_ENV}"
    )


def default_cache_dir() -> Path:
    data = os.environ.get("ALPHAQCHIP_DATA", str(REPO_ROOT / "data"))
    return Path(data) / "cache" / "cce"


def run_cce(
    spec: CceSpec,
    *,
    python: str | None = None,
    cache_dir: str | Path | None = None,
    timeout_s: float = 3600.0,
) -> CceResult:
    """Run (or load from cache) the CCE calculation of ``spec``."""
    key = spec.key()
    cache = Path(cache_dir) if cache_dir is not None else default_cache_dir()
    cached = cache / f"{key}.json"
    if cached.is_file():
        raw = json.loads(cached.read_text())
    else:
        interpreter = find_python(python)
        with tempfile.TemporaryDirectory() as tmp:
            spec_path, out_path = Path(tmp) / "spec.json", Path(tmp) / "result.json"
            spec_path.write_text(json.dumps(spec.worker_json()))
            proc = subprocess.run(
                [interpreter, str(WORKER), str(spec_path), str(out_path)],
                capture_output=True,
                text=True,
                timeout=timeout_s,
                check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"PyCCE worker failed:\n{proc.stderr[-2000:]}")
            raw = json.loads(out_path.read_text())
        raw["spec"] = spec.worker_json()
        cache.mkdir(parents=True, exist_ok=True)
        cached.write_text(json.dumps(raw))
    return CceResult(
        spec_key=key,
        times_ms=np.asarray(spec.times_ms, dtype=float),
        coherence=np.asarray(raw["coherence"], dtype=float),
        bath_sizes=tuple(raw["bath_sizes"]),
        versions=dict(raw["versions"]),
    )


def bath_t2(
    spec: CceSpec,
    *,
    max_extensions: int = 3,
    python: str | None = None,
    cache_dir: str | Path | None = None,
) -> CceResult:
    """Like :func:`run_cce`, but extends the time grid (x4) until the coherence decays."""
    result = run_cce(spec, python=python, cache_dir=cache_dir)
    for _ in range(max_extensions):
        if np.isfinite(result.t2_ms()):
            break
        longer = tuple(float(t) * 4.0 for t in spec.times_ms)
        spec = CceSpec(**{**spec.__dict__, "times_ms": longer})
        result = run_cce(spec, python=python, cache_dir=cache_dir)
    return result


def revival_times(
    t_max_ms: float, points: int, field_tesla: float, gamma_hz_per_t: float
) -> tuple[float, ...]:
    """Total echo times 2 tau at multiples of twice the bath Larmor period (echo revivals).

    Strongly coupled nuclei modulate the echo (ESEEM) at about the Larmor frequency;
    sampling at revivals keeps that modulation from aliasing into the decay."""
    period_ms = 1e3 / (abs(gamma_hz_per_t) * field_tesla)
    step = 2.0 * period_ms * max(1, round(t_max_ms / points / (2.0 * period_ms)))
    return tuple(step * k for k in range(int(t_max_ms // step) + 1))


def qubit_states(spin: float, m_alpha: float, m_beta: float) -> tuple[tuple[float, ...], ...]:
    """Sz-basis vectors (ordered +S ... -S) of the qubit levels m_alpha and m_beta."""
    levels = [spin - k for k in range(round(2 * spin) + 1)]

    def vec(m: float) -> tuple[float, ...]:
        if not any(abs(m - x) < 1e-9 for x in levels):
            raise ValueError(f"m = {m} is not a level of spin {spin}")
        return tuple(1.0 if abs(m - x) < 1e-9 else 0.0 for x in levels)

    return vec(m_alpha), vec(m_beta)
