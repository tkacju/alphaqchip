import json

import networkx as nx
import numpy as np
import pytest

from alphaqchip.architectures import ArchitectureConfig, build_candidate, validate_params
from alphaqchip.candidates.hybrid import (
    HybridCompatibilityError,
    Subsystem,
    check_compatible_conditions,
    merge,
)
from alphaqchip.core.enums import ArchitectureFamily, DegreeOfFreedom, SourceType
from alphaqchip.core.models import Candidate
from alphaqchip.graph.build import cell_graph, tile
from alphaqchip.graph.features import edge_feature_names, graph_to_arrays, node_feature_names
from alphaqchip.materials.descriptors import (
    expected_nuclear_spins_per_molecule,
    nuclear_spin_density,
)
from tests.conftest import ALL_ARCHITECTURES, candidate_for


@pytest.mark.parametrize("option", ALL_ARCHITECTURES)
def test_every_seed_builds_and_round_trips(option: str) -> None:
    cand = candidate_for(option)
    assert cand.contains_toy, "shipped seeds are toy data and must say so"
    restored = Candidate.model_validate_json(cand.model_dump_json())
    assert restored == cand
    assert restored.content_hash() == cand.content_hash()
    json.loads(cand.model_dump_json())  # plain JSON


def test_real_constants_are_not_toy() -> None:
    cand = candidate_for("fullerene/full_15n_c60")
    gamma = cand.component("n").spin.gyromagnetic_ratio  # type: ignore[union-attr]
    assert gamma is not None
    assert gamma.provenance.source_type is SourceType.PHYSICAL_CONSTANT
    assert not gamma.contains_toy
    assert gamma.magnitude("MHz/T") == pytest.approx(-4.3173, rel=1e-3)


def test_fullerene_material_representation() -> None:
    enriched = candidate_for("fullerene/full_15n_12c60")
    mol = enriched.materials["molecule"]
    assert mol.formula_label == "15N@12C60"  # type: ignore[union-attr]
    assert mol.carbon13_fraction == pytest.approx(1e-4)  # type: ignore[union-attr]
    natural = candidate_for("fullerene/full_15n_c60").materials["molecule"]
    assert expected_nuclear_spins_per_molecule(natural) == pytest.approx(60 * 0.0107)  # type: ignore[arg-type]
    # enrichment cost hook raised the material cost
    assert (
        enriched.cost_inputs.material_cost_per_cell.value  # type: ignore[union-attr]
        > candidate_for("fullerene/full_15n_c60").cost_inputs.material_cost_per_cell.value
    )  # type: ignore[union-attr]


def test_crystal_spin_bath_density() -> None:
    cand = candidate_for("diamond/nv_like")
    host = cand.materials["host"]
    density = nuclear_spin_density(host)  # type: ignore[arg-type]
    atoms = host.atom_number_density  # type: ignore[union-attr]
    assert atoms.provenance.source_type.value == "experiment"  # COD diffraction structure
    assert atoms.provenance.fidelity == 6 and not atoms.contains_toy
    assert atoms.magnitude("1/m**3") * 1e-27 == pytest.approx(176.3, rel=0.005)
    assert density == pytest.approx(atoms.magnitude("1/m**3") * 0.0107, rel=1e-9)  # 13C fraction


def test_overrides_set_estimates_and_mark_design_choice() -> None:
    from alphaqchip.architectures import Override

    cand = candidate_for(
        "diamond/nv_like", **{"link.distance": Override(2e-8, unit="m"), "qec.distance": 9}
    )
    link = cand.coupling("link")
    assert link.distance is not None and link.distance.magnitude("nm") == pytest.approx(20.0)
    assert link.distance.provenance.source_type is SourceType.DESIGN_CHOICE
    assert cand.qec.distance == 9
    assert cand.integration.cell_pitch == link.distance  # pitch follows the near-field link


def test_invalid_params_rejected() -> None:
    cfg = ArchitectureConfig(
        name="bad", builder="endohedral_fullerene_site", params={"temperature": "300 K"}
    )
    with pytest.raises(ValueError, match="validation error"):
        validate_params(cfg)


def test_cell_graph_and_tiling() -> None:
    cand = candidate_for("fullerene/full_15n_c60")
    g = cell_graph(cand)
    assert set(g.nodes) == {"e", "n"}
    assert g.has_edge("e", "n") and g.has_edge("e", "e")  # hyperfine + intercell self-loop
    patch = tile(cand, 3, 2)
    assert patch.number_of_nodes() == 3 * 2 * 2
    intercell = [d for _, _, d in patch.edges(data=True) if d["intercell"]]
    assert len(intercell) == (2 * 2) + (3 * 1)  # horizontal + vertical neighbour pairs
    assert nx.is_connected(nx.Graph(patch))


def test_graph_features_for_gnn() -> None:
    arrays = graph_to_arrays(tile(candidate_for("hybrid/fullerene_sic"), 2, 2))
    assert arrays.x.shape == (len(arrays.node_ids), len(node_feature_names()))
    assert arrays.edge_index.shape[0] == 2
    assert arrays.edge_attr.shape == (arrays.edge_index.shape[1], len(edge_feature_names()))
    assert np.isfinite(arrays.x).all()


def test_hybrid_composition() -> None:
    cand = candidate_for("hybrid/fullerene_sic")
    assert cand.family is ArchitectureFamily.HYBRID_NUCLEAR_ELECTRON
    ids = {c.id for c in cand.components}
    assert {"f.e", "f.n", "v.e"} <= ids
    assert cand.component("v.e").dof is DegreeOfFreedom.ELECTRON_SPIN
    assert cand.materials["v.defect"].host == "v.host"  # type: ignore[union-attr]
    sub = Subsystem(dict(cand.materials), cand.components, cand.couplings, cand.operations)
    with pytest.raises(HybridCompatibilityError):
        merge([sub, sub])
    sc = candidate_for("reference/superconducting_transmon")
    with pytest.raises(HybridCompatibilityError):
        check_compatible_conditions(cand.conditions, sc.conditions)


def test_temperature_override() -> None:
    from alphaqchip.config import parse_temperature
    from tests.conftest import _architecture

    t = parse_temperature("77 K")
    cand = build_candidate(_architecture("sic/sic_vsi"), temperature=t)
    assert cand.conditions.temperature.magnitude("K") == pytest.approx(77.0)
    assert parse_temperature(300).magnitude("K") == 300.0  # type: ignore[union-attr]
    with pytest.raises(ValueError, match="temperature"):
        parse_temperature("5 m")
