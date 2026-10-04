"""Catalog of external data sources and how AlphaQChip can reuse them.

Facts marked "verified" were checked against the provider's API or page on the
given date; everything else must be checked on the provider page before use.
Sizes are deliberately omitted unless verified - they change between releases.

Rule for ML-potential training: never merge labels from different DFT settings
(functional, code, pseudopotentials, U values) into one training set without
re-labelling or per-source energy references; use external datasets for
pre-training / foundation models and fine-tune on one consistent label set
(see :func:`alphaqchip.atomistics.datasets.check_label_consistency`).
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict

Relevance = Literal["high", "medium", "low"]
Access = Literal["optimade", "rest", "rest_api_key", "download", "huggingface"]


class ExternalDataset(BaseModel):
    model_config = ConfigDict(frozen=True)

    key: str
    name: str
    url: str
    access: tuple[Access, ...]
    kind: Literal["computed", "experimental", "mixed"]
    level_of_theory: str
    contents: str
    relevance: Relevance
    use_in_alphaqchip: str
    licence: str
    licence_verified: str | None = None
    adapter: str | None = None


CATALOG: tuple[ExternalDataset, ...] = (
    ExternalDataset(
        key="materials_project",
        name="Materials Project",
        url="https://materialsproject.org",
        access=("optimade", "rest_api_key"),
        kind="computed",
        level_of_theory="DFT: GGA/GGA+U and r2SCAN (per property)",
        contents="relaxed inorganic crystal structures, thermodynamic stability, band gaps, more",
        relevance="high",
        use_in_alphaqchip="host structures and atom densities (diamond, SiC, Si, C60 crystals), "
        "stability "
        "screening of hosts, band gaps as descriptors (semi-local gaps are too small)",
        licence="Materials Project terms of use (commonly CC BY 4.0) - verify",
        adapter="alphaqchip.databases.optimade (key-free) / alphaqchip.databases.materials_project",
    ),
    ExternalDataset(
        key="alexandria",
        name="Alexandria",
        url="https://alexandria.icams.rub.de",
        access=("optimade", "download"),
        kind="computed",
        level_of_theory="DFT: PBE and PBEsol (separate OPTIMADE databases)",
        contents="large set of computed (incl. hypothetical) crystal structures",
        relevance="medium",
        use_in_alphaqchip="cross-check functional dependence of host data; extra configurations "
        "for MLIP "
        "pre-training",
        licence="see provider page - verify",
        adapter="alphaqchip.databases.optimade (alexandria-pbe / alexandria-pbesol)",
    ),
    ExternalDataset(
        key="cod",
        name="Crystallography Open Database",
        url="https://www.crystallography.net/cod/",
        access=("optimade", "download"),
        kind="experimental",
        level_of_theory="experiment (X-ray / neutron diffraction)",
        contents="experimental crystal structures incl. molecular crystals",
        relevance="high",
        use_in_alphaqchip="experimental geometries of molecular hosts, fullerene crystals and "
        "spin-qubit "
        "complexes; reference geometries for DFT and MLIP validation",
        licence="CC0 / public domain",
        licence_verified="2026-10-04 (crystallography.net)",
        adapter="alphaqchip.databases.optimade (cod)",
    ),
    ExternalDataset(
        key="cmr",
        name="Computational Materials Repository (C2DB, QPOD, ...)",
        url="https://cmr.fysik.dtu.dk",
        access=("download",),  # OPTIMADE endpoint retired (redirects to optimade.org, 2026-10-04)
        kind="computed",
        level_of_theory="DFT (project-specific)",
        contents="2D materials (C2DB) and point defects in 2D materials (QPOD), among other "
        "projects",
        relevance="medium",
        use_in_alphaqchip="candidate 2D hosts and 2D point-defect qubits (Level 1 of the design "
        "agent); "
        "check QPOD documentation for the available defect properties",
        licence="see provider page - verify",
        adapter=None,
    ),
    ExternalDataset(
        key="jarvis_dft",
        name="JARVIS-DFT",
        url="https://jarvis.nist.gov",
        access=("optimade", "download"),
        kind="computed",
        level_of_theory="DFT: OptB88vdW structures; meta-GGA band gaps for many entries",
        contents="3D and 2D materials with electronic, elastic and other properties",
        relevance="medium",
        use_in_alphaqchip="host band gaps beyond semi-local DFT; 2D hosts",
        licence="see provider page - verify",
        adapter="alphaqchip.databases.optimade (jarvis)",
    ),
    ExternalDataset(
        key="mptrj",
        name="Materials Project Trajectory dataset (MPtrj)",
        url="https://doi.org/10.6084/m9.figshare.23713842",
        access=("download",),
        kind="computed",
        level_of_theory="DFT: GGA/GGA+U (Materials Project relaxations)",
        contents="relaxation trajectories with energies, forces, stresses, magnetic moments",
        relevance="high",
        use_in_alphaqchip="pre-training data behind universal MLIPs (e.g. MACE-MP-0); C and C-N "
        "subsets "
        "for chemical diversity. Contains no collision/implantation configurations.",
        licence="MIT",
        licence_verified="2026-10-04 (figshare API)",
    ),
    ExternalDataset(
        key="omat24",
        name="Open Materials 2024 (OMat24)",
        url="https://huggingface.co/datasets/facebook/OMAT24",
        access=("huggingface",),
        kind="computed",
        level_of_theory="DFT: PBE/PBE+U",
        contents="non-equilibrium inorganic structures (rattled, high-temperature MD, relaxations)",
        relevance="high",
        use_in_alphaqchip="far-from-equilibrium pre-training closest to collision regimes; "
        "foundation-model "
        "starting point for the N + C60 potential before fine-tuning",
        licence="CC BY 4.0",
        licence_verified="2026-10-04 (Hugging Face API)",
    ),
    ExternalDataset(
        key="omol25",
        name="Open Molecules 2025 (OMol25)",
        url="https://huggingface.co/datasets/facebook/OMol25",
        access=("huggingface",),
        kind="computed",
        level_of_theory="DFT: range-separated hybrid (see dataset card)",
        contents="molecular DFT incl. metal complexes and open-shell species",
        relevance="medium",
        use_in_alphaqchip="molecular spin-qubit candidates and molecular MLIPs (Level 1: "
        "generate molecule)",
        licence="access-controlled; licence not verifiable anonymously - verify",
    ),
    ExternalDataset(
        key="tmqm",
        name="tmQM",
        url="https://github.com/uiocompcat/tmQM",
        access=("download",),
        kind="computed",
        level_of_theory="DFT (see repository)",
        contents="transition-metal complexes from the Cambridge Structural Database with DFT "
        "properties",
        relevance="medium",
        use_in_alphaqchip="seed pool for molecular spin qubits (check spin states before use)",
        licence="MIT",
        licence_verified="2026-10-04 (GitHub API)",
    ),
    ExternalDataset(
        key="spice",
        name="SPICE",
        url="https://github.com/openmm/spice-dataset",
        access=("download",),
        kind="computed",
        level_of_theory="DFT: wB97M-D3(BJ)/def2-TZVPPD",
        contents="drug-like small molecules, peptides, dimers",
        relevance="low",
        use_in_alphaqchip="linkers / functional groups only; closed-shell organics",
        licence="MIT (repository)",
        licence_verified="2026-10-04 (GitHub API; check the data record licence)",
    ),
    ExternalDataset(
        key="qm9",
        name="QM9",
        url="https://doi.org/10.6084/m9.figshare.c.978904.v5",
        access=("download",),
        kind="computed",
        level_of_theory="DFT: B3LYP/6-31G(2df,p)",
        contents="small closed-shell organic molecules (C, H, O, N, F)",
        relevance="low",
        use_in_alphaqchip="surrogate-model benchmarking; not spin systems",
        licence="see figshare record - verify",
    ),
    ExternalDataset(
        key="pubchem",
        name="PubChem",
        url="https://pubchem.ncbi.nlm.nih.gov",
        access=("rest",),
        kind="mixed",
        level_of_theory="identity data; computed 3D conformers (force field)",
        contents="compounds: formula, SMILES, InChIKey, computed descriptors, 3D conformers",
        relevance="medium",
        use_in_alphaqchip="identity and geometry of ligands, linkers and small molecules (no 3D "
        "for C60)",
        licence="NCBI usage policies; depositor terms may apply - verify",
        adapter="alphaqchip.databases.pubchem",
    ),
)

_RANK = {"high": 2, "medium": 1, "low": 0}


def datasets(min_relevance: Relevance = "low") -> list[ExternalDataset]:
    floor = _RANK[min_relevance]
    return sorted(
        (d for d in CATALOG if _RANK[d.relevance] >= floor),
        key=lambda d: (-_RANK[d.relevance], d.key),
    )
