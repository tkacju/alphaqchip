"""Bridge from retrieved structures to candidate data (Estimates with provenance).

The atom number density of a host crystal feeds nuclear-spin-bath descriptors.
Computed (DFT) structures get fidelity F3 and a heuristic relative uncertainty
of 2 % (typical semi-local DFT lattice-constant errors of ~0.5-1 % enter the
density cubed); experimental structures get 0.5 %. The uncertainty source
strings say so.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import yaml

from alphaqchip.candidates import CrystalHostSpec
from alphaqchip.core.enums import FidelityLevel, SourceType
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.uncertainty import NormalUncertainty
from alphaqchip.databases.optimade import KNOWN_PROVIDERS, OptimadeStructure
from alphaqchip.databases.records import DatabaseRecord

COMPUTED_REL_STD = 0.02
EXPERIMENTAL_REL_STD = 0.005


def _source(record: DatabaseRecord) -> tuple[SourceType, FidelityLevel, float, str]:
    info = KNOWN_PROVIDERS.get(record.provider)
    if info is not None and info.kind == "experimental":
        return (
            SourceType.EXPERIMENT,
            FidelityLevel.F6_EXPERIMENT,
            EXPERIMENTAL_REL_STD,
            "heuristic: ~0.2 % lattice-parameter uncertainty of diffraction structures",
        )
    return (
        SourceType.SIMULATION,
        FidelityLevel.F3_DFT,
        COMPUTED_REL_STD,
        "heuristic: semi-local DFT lattice constants within ~0.5-1 % (density cubed)",
    )


def atom_density_estimate(structure: OptimadeStructure, record: DatabaseRecord) -> Estimate:
    density = structure.atom_number_density_per_m3
    if density is None:
        raise ValueError(
            f"{record.provider}:{structure.id} is not a 3D-periodic structure with a lattice"
        )
    source, fidelity, rel_std, why = _source(record)
    return Estimate(
        value=density,
        unit="1/m**3",
        uncertainty=NormalUncertainty(std=rel_std * density, lower=0.0, source=why),
        provenance=record.provenance(
            source_type=source,
            fidelity=fidelity,
            notes=f"density = nsites / |det(lattice)| = {structure.nsites} / "
            f"{structure.volume_angstrom3:.4f} A^3",
        ),
    )


def crystal_host_spec(
    structure: OptimadeStructure,
    record: DatabaseRecord,
    *,
    name: str,
    host: str,
    polytype: str | None = None,
    isotopes: Mapping[str, Mapping[int, float]] | None = None,
) -> CrystalHostSpec:
    return CrystalHostSpec(
        name=name,
        host=host,
        polytype=polytype,
        composition=structure.atomic_fractions,
        isotopes={el: dict(f) for el, f in (isotopes or {}).items()},
        atom_number_density=atom_density_estimate(structure, record),
    )


def density_yaml_snippet(structure: OptimadeStructure, record: DatabaseRecord) -> str:
    """YAML block for ``params.host.atom_number_density`` in architecture configs."""
    est = atom_density_estimate(structure, record)
    unc = est.uncertainty
    assert isinstance(unc, NormalUncertainty)
    block = {
        "atom_number_density": {
            "value": float(f"{est.value:.6e}"),
            "unit": "1/m**3",
            "std": float(f"{unc.std:.3e}"),
            "uncertainty_source": unc.source,
            "source": est.provenance.source_type.value,
            "fidelity": int(est.provenance.fidelity),
            "reference": est.provenance.reference,
            "notes": est.provenance.notes,
        }
    }
    return yaml.safe_dump(block, sort_keys=False, width=110)


def bath_structure(structure: OptimadeStructure, record: DatabaseRecord) -> Any:
    """Periodic structure for spin-bath (CCE) calculations, with the record's provenance."""
    from alphaqchip.spin.cce import Structure, triples

    if (
        not structure.is_3d_periodic
        or structure.lattice_vectors is None
        or structure.cartesian_site_positions is None
        or structure.species_at_sites is None
    ):
        raise ValueError(f"{record.entry_id}: not a 3D-periodic structure with site positions")
    return Structure(
        cell=triples(structure.lattice_vectors),
        symbols=tuple(structure.site_symbols),
        positions=triples(structure.cartesian_site_positions),
        source={
            "database": record.database,
            "entry": record.entry_id,
            "reference": record.reference,
            "level_of_theory": record.level_of_theory or "",
            "licence": record.licence or "",
            "url": record.url,
            "retrieved": record.retrieved_at.date().isoformat(),
        },
    )
