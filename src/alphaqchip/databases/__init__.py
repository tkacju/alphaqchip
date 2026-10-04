"""Reuse of external DFT, crystallographic and chemical databases.

Assessment (2026-10-04) of what is useful for AlphaQChip, and how it is used:

* **OPTIMADE** (no key; Materials Project, Alexandria, COD, NOMAD, JARVIS,
  OQMD, AFLOW, CMR, ...): crystal structures of hosts (diamond, SiC, Si, hBN,
  C60 crystals) -> atom number densities for nuclear-spin-bath descriptors,
  starting geometries for atomistics, DFT stability data (Materials Project
  exposes energy above hull per functional). Experimental structures from COD.
* **Materials Project native API** (free key, ``MP_API_KEY``): band gaps,
  formation energies, symmetry - host descriptors and cheap feasibility filters.
  Band gaps are functional-dependent (GGA underestimates) and are labelled so.
* **PubChem** (no key): identity (formula, SMILES, InChIKey) and computed 3D
  conformers of small molecules (ligands, linkers). PubChem provides no 3D
  conformer for C60.
* **MLIP training data** (download): MPtrj and OMat24 for pre-training /
  foundation models, tmQM and OMol25 for molecular spin-qubit candidates. See
  :mod:`alphaqchip.databases.catalog`. None contains N + C60 implantation
  trajectories; targeted DFT remains necessary.

Every retrieved value carries a :class:`~alphaqchip.databases.records.DatabaseRecord`
(provider, entry id, URL, retrieval time, licence note) that becomes the
provenance of the Estimates built from it. Responses are cached on disk
(``$ALPHAQCHIP_DATA/cache/databases``); with ``ALPHAQCHIP_OFFLINE=1`` only the
cache is used, which is how compute nodes without internet access run.
"""
