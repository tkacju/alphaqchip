"""DFT labels for ML-potential training: Quantum ESPRESSO inputs and output collection.

One pw.x run per frame, so a SLURM array labels a configuration set
(``configs/experiment/dft_label_nc60.yaml``). Inputs are written with ASE
(``espresso-in``); outputs are read with ASE (``espresso-out``), checked for
SCF convergence and written as labelled extXYZ with a DFT manifest, which
:func:`~alphaqchip.atomistics.datasets.check_label_consistency` uses to refuse
mixing levels of theory. All frames of a set share one :class:`QESettings`.

Choices to confirm before production (docs/roadmap.md, NequIP step 1 and 3):
spin-polarised PBE with D3(BJ) dispersion, spin unconstrained (smearing,
starting magnetisation on N only), Gamma point in a vacuum box. The
pseudopotentials are the SSSP PBE efficiency files for C and N
(:data:`SSSP_EFFICIENCY`, checked on 2026-10-04 against the official SSSP
1.3.0 metadata: unchanged since 1.1); the job uses the larger recommended
cutoff, 60 Ry / 480 Ry (N). The pseudopotential directory comes from
``ESPRESSO_PSEUDO`` on the cluster (not written into the inputs), and
:func:`verify_pseudopotentials` checks names and MD5 sums before pw.x runs.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field

from alphaqchip.atomistics.datasets import DatasetManifest, LabelSource
from alphaqchip.core.enums import FidelityLevel, SourceType
from alphaqchip.core.provenance import Provenance

FRAME_PATTERN = "frame_{index:04d}"
#: SSSP 1.3.0 PBE efficiency entries (identical in 1.1 and 1.2.1), from the SSSP JSON
#: metadata on Materials Cloud Archive (record rcyfm-68h65), read 2026-10-04.
SSSP_EFFICIENCY: dict[str, dict[str, Any]] = {
    "C": {"filename": "C.pbe-n-kjpaw_psl.1.0.0.UPF", "md5": "5d2aebdfa2cae82b50a7e79e9516da0f",
          "library": "pslibrary 1.0.0 PAW", "cutoff_wfc_ry": 45.0, "cutoff_rho_ry": 360.0},
    "N": {"filename": "N.pbe-n-radius_5.UPF", "md5": "16739722b17309cd8fe442a2ace49922",
          "library": "THEOS", "cutoff_wfc_ry": 60.0, "cutoff_rho_ry": 480.0},
}  # fmt: skip


def verify_pseudopotentials(
    directory: str | Path, expected: dict[str, dict[str, Any]] | None = None
) -> list[str]:
    """Problems with the pseudopotential files (missing, MD5 mismatch); empty if all is well."""
    problems = []
    for element, entry in (expected or SSSP_EFFICIENCY).items():
        path = Path(directory) / entry["filename"]
        if not path.is_file():
            problems.append(f"{element}: {path} missing")
        elif hashlib.md5(path.read_bytes()).hexdigest() != entry["md5"]:
            problems.append(f"{element}: {path.name} MD5 differs from SSSP")
    return problems


class QESettings(BaseModel):
    """Level of theory and numerics of one labelled set (pw.x, ASE input writer)."""

    model_config = ConfigDict(frozen=True, extra="forbid")

    pseudopotentials: dict[str, str] = Field(
        description="element -> UPF file name in $ESPRESSO_PSEUDO (e.g. SSSP efficiency)"
    )
    pseudopotential_family: str = "SSSP 1.3.0 PBE efficiency"
    ecutwfc_ry: float = Field(default=60.0, gt=0)
    ecutrho_ry: float = Field(default=480.0, gt=0)
    dispersion: Literal["none", "d3bj"] = "d3bj"
    smearing_ry: float = Field(default=0.005, gt=0)
    conv_thr_per_atom: float = Field(default=1e-9, gt=0)
    mixing_beta: float = Field(default=0.3, gt=0, le=1)
    electron_maxstep: int = Field(default=300, ge=1)
    starting_magnetization: dict[str, float] = Field(
        default_factory=lambda: {"N": 0.6},
        description="fraction of valence electrons (-1..1); N: 3 unpaired of 5 -> 0.6",
    )

    def input_data(self, atoms: Any) -> dict[str, dict[str, Any]]:
        symbols = set(atoms.get_chemical_symbols())
        spin = any(self.starting_magnetization.get(s, 0.0) for s in symbols)
        system: dict[str, Any] = {
            "ecutwfc": self.ecutwfc_ry,
            "ecutrho": self.ecutrho_ry,
            "occupations": "smearing",
            "smearing": "gaussian",
            "degauss": self.smearing_ry,
            "nspin": 2 if spin else 1,
        }
        if self.dispersion == "d3bj":
            system.update({"vdw_corr": "dft-d3", "dftd3_version": 4})
        return {
            "control": {
                "calculation": "scf",
                "tprnfor": True,
                "prefix": "frame",
                "outdir": "./tmp",
            },
            "system": system,
            "electrons": {
                "conv_thr": float(f"{self.conv_thr_per_atom * len(atoms):.3g}"),
                "mixing_beta": self.mixing_beta,
                "electron_maxstep": self.electron_maxstep,
            },
        }

    def label_source(self, code_version: str | None) -> LabelSource:
        functional = "PBE" + ("-D3(BJ)" if self.dispersion == "d3bj" else "")
        cutoff = f"ecutwfc {self.ecutwfc_ry:g} Ry / ecutrho {self.ecutrho_ry:g} Ry"
        return LabelSource(
            method="dft",
            code=f"Quantum ESPRESSO {code_version or '?'}",
            functional=functional,
            basis_or_cutoff=f"{cutoff}; {self.pseudopotential_family}",
            spin_polarized=True,
            charge=0,
            notes="Gamma point, vacuum box, gaussian smearing "
            f"{self.smearing_ry:g} Ry, unconstrained spin",
        )


def write_qe_inputs(
    frames: Sequence[Any], directory: str | Path, settings: QESettings
) -> list[Path]:
    """``frame_NNNN.pwi`` per frame plus ``index.json`` (frame info, settings)."""
    from ase.io.espresso import write_espresso_in

    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    paths, index = [], []
    for i, atoms in enumerate(frames):
        atoms = atoms.copy()
        missing = set(atoms.get_chemical_symbols()) - set(settings.pseudopotentials)
        if missing:
            raise ValueError(f"no pseudopotential for {sorted(missing)}")
        # ASE writes the initial moment of a species as its starting_magnetization
        atoms.set_initial_magnetic_moments(
            [settings.starting_magnetization.get(s, 0.0) for s in atoms.get_chemical_symbols()]
        )
        path = root / f"{FRAME_PATTERN.format(index=i)}.pwi"
        with path.open("w") as handle:
            write_espresso_in(
                handle,
                atoms,
                input_data=settings.input_data(atoms),
                pseudopotentials={s: settings.pseudopotentials[s] for s in set(atoms.symbols)},
                kpts=None,  # Gamma point
            )
        paths.append(path)
        index.append({"frame": i, "file": path.name, "info": _jsonable(atoms.info)})
    (root / "index.json").write_text(
        json.dumps({"settings": settings.model_dump(), "frames": index}, indent=2)
    )
    return paths


def _jsonable(info: dict[str, Any]) -> dict[str, Any]:
    out = {}
    for key, value in info.items():
        out[key] = value.item() if hasattr(value, "item") else value
    return out


_VERSION = re.compile(r"Program PWSCF v\.?\s*([0-9][0-9A-Za-z.\-]*)")


def read_qe_output(path: Path) -> tuple[Any | None, str, str | None]:
    """(labelled Atoms or None, status, QE version) from one pw.x output."""
    from ase.io import read

    if not path.is_file():
        return None, "missing", None
    text = path.read_text(errors="replace")
    match = _VERSION.search(text)
    version = match.group(1) if match else None
    if "convergence has been achieved" not in text:
        return None, "not_converged", version
    try:
        atoms = read(path, format="espresso-out", index=-1)
    except Exception as exc:  # report the frame, keep collecting the others
        return None, f"unreadable: {type(exc).__name__}", version
    return atoms, "ok", version


def collect_labels(
    directory: str | Path,
    out: str | Path,
    settings: QESettings,
    *,
    reader: Callable[[Path], tuple[Any | None, str, str | None]] = read_qe_output,
) -> dict[str, Any]:
    """Read every ``frame_NNNN.pwo``; write labelled.extxyz, failed.json and manifest.json."""
    from ase.io import write

    root, target = Path(directory), Path(out)
    target.mkdir(parents=True, exist_ok=True)
    index = json.loads((root / "index.json").read_text())
    labelled, failed, versions = [], [], set()
    for entry in index["frames"]:
        path = root / entry["file"].replace(".pwi", ".pwo")
        atoms, status, version = reader(path)
        if version:
            versions.add(version)
        if atoms is None:
            failed.append({"frame": entry["frame"], "file": path.name, "status": status})
            continue
        atoms.info.update(entry["info"])
        atoms.info["label_source"] = "DFT (Quantum ESPRESSO)"
        labelled.append(atoms)
    if len(versions) > 1:
        raise ValueError(f"outputs from several QE versions {sorted(versions)}; relabel uniformly")
    if labelled:
        write(target / "labelled.extxyz", labelled, format="extxyz")
    (target / "failed.json").write_text(json.dumps(failed, indent=2))
    manifest = DatasetManifest(
        name="nc60_dft",
        files=["labelled.extxyz"],
        labels=settings.label_source(next(iter(versions), None)),
        intended_use="N + C60 implantation potential (NequIP); frames >= 0.8 A N-C",
        provenance=Provenance(
            source_type=SourceType.SIMULATION,
            fidelity=FidelityLevel.F3_DFT,
            simulator="Quantum ESPRESSO pw.x",
            simulator_version=next(iter(versions), None),
            notes="labels of nc60_configurations",
        ),
    )
    (target / "manifest.json").write_text(json.dumps(manifest.model_dump(mode="json"), indent=2))
    return {"labelled": len(labelled), "failed": len(failed), "qe_versions": sorted(versions)}
