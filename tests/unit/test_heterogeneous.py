"""Heterogeneous architectures by role: builder, composition rules, cost parts, search, reports."""

from __future__ import annotations

import re
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest

import alphaqchip.evaluation.pipeline as pipeline_module
from alphaqchip.architectures.base import Override
from alphaqchip.candidates.hybrid import Subsystem
from alphaqchip.core.enums import (
    ArchitectureFamily,
    ComponentRole,
    DesignLevel,
    InterconnectKind,
    ReadoutScheme,
)
from alphaqchip.core.estimate import Estimate
from alphaqchip.core.models import CostInputs, ManufacturingSpec, PartSpec
from alphaqchip.evaluation.pipeline import Pipeline
from alphaqchip.optimization.search_space import CategoricalVariable, FamilySpace, SearchSpace
from alphaqchip.reporting import architecture_class_section, invalid_genomes_section
from alphaqchip.workflows.search import invalid_reason
from tests.conftest import candidate_for

LIBRARY = "heterogeneous/role_library"
SEEDS = {
    "fullerene": "fullerene/full_15n_c60",
    "sic": "sic/sic_vsi",
    "diamond": "diamond/nv_like",
}


def roles(memory: str, processor: str, readout: str | None = None, init: str | None = None,
          link: str | None = None) -> dict[str, Any]:  # fmt: skip
    return {
        "roles.memory": memory,
        "roles.processor": processor,
        "roles.readout": readout or processor,
        "roles.initialization": init or processor,
        "roles.interconnect": link or processor,
    }


def homogeneous(platform: str, carrier: str) -> dict[str, Any]:
    return roles(f"{platform}.{carrier}", platform)


# ------------------------------------------------------------------ builder
def test_library_default_is_the_requirement_example() -> None:
    cand = candidate_for(LIBRARY)
    assert cand.family is ArchitectureFamily.HETEROGENEOUS
    assert cand.id.startswith("hetero-")
    assert cand.name == "proc molecule | mem molecule.n | read+init+link sic"
    assert candidate_for(LIBRARY, **homogeneous("sic", "nuclear")).name == "sic only | mem sic.n"
    roles_ = cand.role_platforms()
    assert roles_["memory"] == roles_["processor"] == "molecule (generic S=1/2 complex)"
    assert roles_["readout"] == roles_["initialization"] == "V_Si- in 4H-SiC"
    assert roles_["interconnect"] == "photonic"
    assert cand.cell_platforms() == ["V_Si- in 4H-SiC", "molecule (generic S=1/2 complex)"]
    c = cand.cell
    assert c.data_component == "molecule.n" and c.ancilla_component == "molecule.e"
    assert c.two_qubit_gate == ("molecule.cnot_en", "molecule.cz_ee", "molecule.cnot_en")
    assert c.measurement == ("molecule.cnot_en", "swap_molecule_sic", "sic.readout_e")
    assert c.reset == ("sic.init_e", "swap_molecule_sic", *("molecule.cnot_en",) * 3)
    assert [p.name for p in cand.parts] == ["sic"]
    assert cand.component("sic.e").role is ComponentRole.READOUT_UNIT
    assert cand.coupling("iface_molecule_sic").intercell is False
    # the chip field is the processor's design field (molecular seed: 0.35 T)
    assert cand.conditions.magnetic_field.magnitude("T") == pytest.approx(0.35)
    assert "platform:molecular_spin" in cand.tags and "platform:sic_defect" in cand.tags


def test_unused_library_entries_do_not_change_the_candidate() -> None:
    a = candidate_for(LIBRARY, **homogeneous("sic", "electron"))
    b = candidate_for(
        LIBRARY,
        **homogeneous("sic", "electron"),
        **{"platforms.fullerene.link.distance": Override(2.0, unit="nm")},
    )
    assert a.id == b.id
    assert set(a.builder_params["platforms"]) == {"sic"}


@pytest.mark.parametrize("platform", sorted(SEEDS))
@pytest.mark.parametrize("carrier", ["electron", "nuclear"])
def test_homogeneous_assignment_reproduces_the_platform_seed(
    pipeline: Pipeline, monkeypatch: pytest.MonkeyPatch, platform: str, carrier: str
) -> None:
    """Every output equals the single-platform evaluation under identical random draws."""
    monkeypatch.setattr(pipeline_module, "rng_for", lambda _hash, seed: np.random.default_rng(seed))
    role_based = candidate_for(LIBRARY, **homogeneous(platform, carrier))
    seed = candidate_for(SEEDS[platform], data_qubit=carrier)
    assert role_based.family is seed.family
    ea = pipeline.evaluate(role_based, n_samples=32, seed=3)
    eb = pipeline.evaluate(seed, n_samples=32, seed=3)
    outputs = {k.replace(f"{platform}.", ""): v for k, v in ea.outputs.items()}
    assert set(outputs) == set(eb.outputs)
    for key, est in eb.outputs.items():
        a, b = outputs[key].statistic("median"), est.statistic("median")
        assert np.isclose(a, b, rtol=1e-12, equal_nan=True), key
    assert not ea.heterogeneous and ea.outputs["architecture.platform_count"].value == 1


def test_interfaces_and_cell_routing_for_three_platforms() -> None:
    cand = candidate_for(
        LIBRARY,
        **roles("fullerene.nuclear", "sic", readout="molecule", init="sic"),
        **{"interface.distance": Override(3.0, unit="nm")},
    )
    c = cand.cell
    assert c.data_component == "fullerene.n" and c.ancilla_component == "sic.e"
    to_proc = ("fullerene.cnot_en", "swap_fullerene_sic")
    assert c.two_qubit_gate == (*to_proc, "sic.cz_ee", *reversed(to_proc))
    assert c.measurement == (*to_proc, "swap_molecule_sic", "molecule.readout_e")
    assert c.reset == ("sic.init_e", "swap_fullerene_sic", *("fullerene.cnot_en",) * 3)
    assert {p.name for p in cand.parts} == {"fullerene", "molecule"}
    assert cand.role_platforms()["readout"] == "molecule (generic S=1/2 complex)"
    assert len(cand.cell_platforms()) == 3


def test_electron_memory_on_another_platform_uses_one_swap_each_way() -> None:
    cand = candidate_for(
        LIBRARY,
        **roles("molecule.electron", "sic"),
        **{"interface.distance": Override(3.0, unit="nm")},
    )
    c = cand.cell
    assert c.two_qubit_gate == ("swap_molecule_sic", "sic.cz_ee", "swap_molecule_sic")
    assert c.reset == ("sic.init_e", "swap_molecule_sic")


# ----------------------------------------------------------- chip composition
def test_chip_composition_rules() -> None:
    cand = candidate_for(LIBRARY)  # molecule processor, SiC readout / init / interconnect
    molecule = candidate_for("molecular_spin/generic_s_half")
    sic = candidate_for("sic/sic_vsi")
    a, am, asic = cand.scaling.addressing, molecule.scaling.addressing, sic.scaling.addressing
    assert a.control_lines_per_cell == am.control_lines_per_cell + asic.control_lines_per_cell
    assert a.readout is asic.readout is ReadoutScheme.INDIVIDUAL
    assert a.min_spatial_pitch is not None and a.min_spatial_pitch.magnitude("nm") == 300
    assert a.spectral_slots is not None and a.spectral_slots.magnitude("") == 50
    assert cand.scaling.module.interconnect is InterconnectKind.PHOTONIC
    assert cand.scaling.module.link_error == sic.scaling.module.link_error
    assert cand.scaling.module.cells_per_tile == molecule.scaling.module.cells_per_tile
    per_cell = cand.scaling.calibration.parameters_per_cell
    assert per_cell == 2 * molecule.scaling.calibration.parameters_per_cell
    assert cand.integration.requires_optical_access and cand.integration.requires_microwave_delivery
    assert cand.integration.cell_pitch is not None
    assert cand.integration.cell_pitch.magnitude("nm") == pytest.approx(2.0)  # molecule link
    assert cand.manufacturing == molecule.manufacturing
    assert cand.parts[0].manufacturing == sic.manufacturing
    assert cand.parts[0].cost_inputs == sic.cost_inputs


def test_chip_choices_override_the_composition() -> None:
    cand = candidate_for(
        LIBRARY,
        **{
            "chip.cells_per_tile": 64,
            "chip.io_demultiplexing": 256,
            "chip.spectral_slots": 1000.0,
            "roles.interconnect": "molecule",
        },
    )
    assert cand.scaling.module.cells_per_tile == 64
    assert cand.scaling.addressing.io_demultiplexing == 256
    slots = cand.scaling.addressing.spectral_slots
    assert slots is not None and slots.magnitude("") == 1000.0
    assert slots.provenance.source_type.value == "design_choice"
    assert cand.scaling.module.interconnect is InterconnectKind.NONE  # molecule: no module link
    assert cand.role_platforms()["interconnect"] == "none"


# ------------------------------------------------------------------ validity
@pytest.mark.parametrize(
    ("overrides", "reason"),
    [
        ({"roles.processor": "transmon"}, "unknown platform 'transmon'"),
        ({**homogeneous("molecule", "electron"), "roles.memory": "molecule.spin"},
         "must end in '.electron' or '.nuclear'"),
        ({"roles.readout": "sic.nuclear"}, "must name a platform"),
        ({**roles("sic.electron", "sic", readout="diamond")}, "different host crystals"),
        ({"platforms.sic.defect.depth_below_surface": Override(50.0, unit="nm")},
         "below the surface cannot take part"),
        ({"interface.distance": Override(1.1, unit="nm")}, "more than 1/10 as strongly"),
        ({**roles("sic.electron", "sic", link="fullerene")}, "provides no module-to-module link"),
        ({"platforms.sic.scaling.addressing.control": "individual"},
         "different control schemes"),
    ],
)  # fmt: skip
def test_impossible_combinations_are_rejected_with_a_reason(
    overrides: dict[str, Any], reason: str
) -> None:
    with pytest.raises(ValueError, match=re.escape(reason)) as info:
        candidate_for(LIBRARY, **overrides)
    assert reason in invalid_reason(info.value)  # the one-line reason a search records


def test_dipolar_interface_selectivity_limit() -> None:
    from alphaqchip.architectures.heterogeneous import max_dipolar_interface_distance

    for s in (3.0, 10.0, 100.0):
        r = max_dipolar_interface_distance(2.0, s)
        assert (np.hypot(2.0, r) / r) ** 3 == pytest.approx(s)  # neighbour above the pitch
    assert candidate_for(LIBRARY, **{"interface_selectivity": 3.0,
                                     "interface.distance": Override(1.1, unit="nm")})  # fmt: skip


def test_nuclear_memory_needs_a_nuclear_spin() -> None:
    with pytest.raises(ValueError, match="has no driven nuclear spin") as info:
        candidate_for(
            LIBRARY,
            **homogeneous("molecule", "nuclear"),
            **{"platforms.molecule.nuclear": None},
        )
    assert "has no driven nuclear spin" in invalid_reason(info.value)


def test_seed_entries_must_come_from_spin_site_builders() -> None:
    from alphaqchip.architectures.heterogeneous import _from_seed

    with pytest.raises(ValueError, match="cannot be a platform"):
        _from_seed({"builder": "superconducting_reference", "params": {}})
    entry = _from_seed({"builder": "sic_defect_site", "params": {"temperature": "300 K", "a": 1}})
    assert entry == {"platform": "sic_defect", "a": 1}


# ---------------------------------------------------------------- cost parts
def test_cost_stage_adds_part_costs_and_multiplies_part_yields(pipeline: Pipeline) -> None:
    base = candidate_for("sic/sic_vsi")
    usd = lambda v: Estimate.exact(v, "USD")  # noqa: E731
    watt = lambda v: Estimate.exact(v, "W")  # noqa: E731
    exact_costs = CostInputs(
        material_cost_per_cell=usd(1.0), fabrication_cost_per_cell=usd(2.0),
        control_cost_per_cell=usd(3.0), fixed_infrastructure_cost=usd(100.0),
        control_power_per_cell=watt(0.5), fixed_power=watt(10.0),
    )  # fmt: skip
    single = base.model_copy(
        update={
            "cost_inputs": exact_costs,
            "manufacturing": ManufacturingSpec(synthesis_yield=Estimate.exact(0.5)),
        }
    )
    part = PartSpec(
        name="extra",
        manufacturing=ManufacturingSpec(synthesis_yield=Estimate.exact(0.25)),
        cost_inputs=CostInputs(material_cost_per_cell=usd(4.0), fixed_power=watt(5.0)),
    )
    double = single.model_copy(update={"parts": (part,)})
    e1 = pipeline.evaluate(single, n_samples=16, seed=0)
    e2 = pipeline.evaluate(double, n_samples=16, seed=0)
    assert e1.outputs["cost.cell_yield"].value == pytest.approx(0.5)
    assert e2.outputs["cost.cell_yield"].value == pytest.approx(0.125)
    assert e1.outputs["cost.marginal_per_cell"].value == pytest.approx(6.0)
    assert e2.outputs["cost.marginal_per_cell"].value == pytest.approx(10.0)
    assert e2.outputs["architecture.fabricated_parts"].value == 2
    # missing part inputs count as zero, without a "missing" flag for the part
    assert not any("parts[extra]" in f and "missing" in f for f in e2.flags)


def test_part_names_are_unique() -> None:
    cand = candidate_for("sic/sic_vsi")
    with pytest.raises(ValueError, match="duplicate part name"):
        type(cand).model_validate({**cand.model_dump(), "parts": [{"name": "a"}, {"name": "a"}]})


def test_prefixing_renames_the_spin_bath_material() -> None:
    cand = candidate_for("sic/sic_vsi")
    sub = Subsystem(dict(cand.materials), cand.components, cand.couplings, cand.operations)
    electron = next(c for c in sub.prefixed("x").components if c.id == "x.e")
    assert electron.coherence is not None and electron.coherence.bath is not None
    assert electron.coherence.bath.material == "x.host"


# -------------------------------------------------------- platform labelling
@pytest.mark.parametrize(
    ("option", "heterogeneous"),
    [
        ("hybrid/fullerene_sic", True),
        ("hybrid/spin_photonic_sic", True),
        ("sic/sic_vsi", False),  # photonic module interconnect is not a cell function
        ("reference/superconducting_transmon", False),
        ("fullerene/full_15n_c60", False),
    ],
)
def test_cell_platforms_classify_existing_families(option: str, heterogeneous: bool) -> None:
    assert (len(candidate_for(option).cell_platforms()) > 1) is heterogeneous


# -------------------------------------------------------------------- search
def test_seed_genomes_fill_the_first_generation_first() -> None:
    from alphaqchip.config import load_config

    cfg, _ = load_config(["search=toy_heterogeneous"])
    space = cfg.search.space
    assert space is not None
    seeds = space.seed_genomes(np.random.default_rng(0))
    assert len(seeds) == len(space.families[0].seeds) == 10
    homogeneous_seeds = [
        g for g in seeds
        if len({g.values[f"roles.{r}"].split(".")[0]
                for r in ("memory", "processor", "readout", "initialization")}) == 1
    ]  # fmt: skip
    assert len(homogeneous_seeds) == 8
    assert all(len(g.values) == len(space.families[0].variables) for g in seeds)


def test_family_seeds_are_validated() -> None:
    var = CategoricalVariable(path="roles.processor", choices=["sic"], level=DesignLevel(2))
    with pytest.raises(ValueError, match="unknown variables"):
        FamilySpace(architecture=LIBRARY, variables=[var], seeds=[{"roles.memory": "x"}])
    with pytest.raises(ValueError, match="not in choices"):
        FamilySpace(architecture=LIBRARY, variables=[var], seeds=[{"roles.processor": "x"}])
    space = SearchSpace(families=[FamilySpace(architecture=LIBRARY, variables=[var])])
    assert space.seed_genomes(np.random.default_rng(0)) == []


# ------------------------------------------------------------------- reports
def test_architecture_class_section_never_names_a_single_winner(
    pipeline: Pipeline, app_config: Any
) -> None:
    evaluations = [
        pipeline.evaluate(candidate_for(LIBRARY, **homogeneous("sic", "electron")), n_samples=32),
        pipeline.evaluate(candidate_for(LIBRARY), n_samples=32),
    ]
    assert [e.heterogeneous for e in evaluations] == [False, True]
    search = app_config.search
    targets = {t.value: search.target_objectives(t) for t in search.targets}
    text = architecture_class_section(evaluations, targets, search.feasibility_probability)
    assert "1 homogeneous, 1 heterogeneous" in text
    for target in targets:
        assert f"  {target}: feasible" in text
    assert "winner" not in text.lower()
    assert "CAUTION" not in text
    assert architecture_class_section(evaluations[:1], targets, None) == ""
    flagged = architecture_class_section(
        evaluations, targets, None, caveats=["hybrid/x (heterogeneous only): a.b"]
    )
    assert "CAUTION" in flagged and "hybrid/x (heterogeneous only): a.b" in flagged


def test_invalid_genomes_section_groups_reasons() -> None:
    points = [
        SimpleNamespace(candidate_id="invalid", reason="interface a-b at 1.5 nm is too far"),
        SimpleNamespace(candidate_id="invalid", reason="interface a-b at 2.25 nm is too far"),
        SimpleNamespace(candidate_id="x", reason=None),
    ]
    text = invalid_genomes_section(points, resampled={"two host crystals ['4H-SiC']": 3})
    assert "5 proposals could not be built: 3 redrawn before evaluation, 2 evaluated" in text
    assert "    2 x interface a-b at # nm is too far" in text
    assert "    3 x two host crystals ['4H-SiC']" in text  # '4H' is not a number
    assert invalid_genomes_section(points[2:]) == ""


def test_fixed_assumptions_apply_to_every_genome() -> None:
    var = CategoricalVariable(path="roles.processor", choices=["sic"], level=DesignLevel(2))
    fixed = {
        "interface_selectivity": 30.0,
        "platforms.sic.defect.depth_below_surface": {"value": 0.5, "unit": "nm"},
    }
    space = SearchSpace(families=[FamilySpace(architecture=LIBRARY, variables=[var], fixed=fixed)])
    overrides = space.overrides(space.sample(np.random.default_rng(0)))
    assert overrides["interface_selectivity"].value == 30.0
    assert overrides["platforms.sic.defect.depth_below_surface"].unit == "nm"
    cand = candidate_for(LIBRARY, **overrides)  # a fixed assumption changes the design
    assert cand.id != candidate_for(LIBRARY).id
    with pytest.raises(ValueError, match="both searched and fixed"):
        FamilySpace(architecture=LIBRARY, variables=[var], fixed={"roles.processor": "sic"})


def test_architecture_class_summary_is_structured(pipeline: Pipeline, app_config: Any) -> None:
    from alphaqchip.reporting import architecture_class_summary

    evaluations = [
        pipeline.evaluate(candidate_for(LIBRARY, **homogeneous("sic", "electron")), n_samples=32),
        pipeline.evaluate(candidate_for(LIBRARY), n_samples=32),
    ]
    search = app_config.search
    targets = {t.value: search.target_objectives(t) for t in search.targets}
    summary = architecture_class_summary(evaluations, targets, search.feasibility_probability)
    assert summary is not None
    assert summary["designs"] == {"homogeneous": 1, "heterogeneous": 1}
    for entry in summary["targets"].values():
        assert set(entry) >= {"feasible"} and ("front" in entry) != ("nearest" in entry)
        for near in entry.get("nearest", {}).values():
            assert near["design"] and near["probability"] >= 0
