"""End-to-end dossier: every aspect resolved, statuses from provenance, toy origins."""

from __future__ import annotations

import pytest

from alphaqchip.architectures import build_candidate
from alphaqchip.cli.main import main
from alphaqchip.config import list_options, load_architecture, load_config
from alphaqchip.dossier import REGISTRY, Status, assess, render, score
from alphaqchip.workflows.evaluate_candidate import build_pipeline


@pytest.fixture(scope="module")
def pipeline():
    cfg, _ = load_config([])
    return build_pipeline(cfg.physics, cfg.cost, cfg.scaling)


def _dossier(pipeline, option):
    cand = build_candidate(load_architecture(option))
    ev = pipeline.evaluate(cand, n_samples=64, seed=1)
    return cand, ev, {r.aspect.id: r for r in assess(cand, ev)}


def test_registry_ids_are_unique_and_layered():
    ids = [a.id for a in REGISTRY]
    assert len(ids) == len(set(ids)) >= 40
    layers = [a.layer for a in REGISTRY]
    assert layers == sorted(layers, key=lambda layer: int(layer.split()[0]))  # chain order


@pytest.mark.parametrize("option", list_options("architecture"))
def test_every_aspect_resolves_for_every_seed(pipeline, option):
    cand = build_candidate(load_architecture(option))
    ev = pipeline.evaluate(cand, n_samples=32, seed=1)
    results = assess(cand, ev)
    assert len(results) == len(REGISTRY)
    assert all(isinstance(r.status, Status) for r in results)
    assert render(cand, ev, results).startswith("# Dossier")


def test_literature_seed_scores_above_its_toy_parent(pipeline):
    _, _, toy = _dossier(pipeline, "fullerene/full_15n_c60")
    _, _, lit = _dossier(pipeline, "fullerene/n15_c60_literature")
    assert score(list(lit.values())).good > score(list(toy.values())).good
    assert lit["coh.T1_processor"].status is Status.COMPUTED
    assert lit["material.phonons"].status is Status.SOURCED  # Orbach gap, Morton 2006
    assert lit["spin.hyperfine"].status is Status.SOURCED
    assert lit["coh.bath"].status is Status.COMPUTED  # CCE exponent
    assert lit["coh.T1_data"].status is Status.HEURISTIC  # scaled 15N T1
    assert toy["coh.T1_processor"].status is Status.TOY


def test_toy_aspects_name_their_origin(pipeline):
    _, _, lit = _dossier(pipeline, "fullerene/n15_c60_literature")
    assert "operations[cz_ee].control_error" in lit["gate.link"].source
    assert "TOY rule in toy.gates" in lit["gate.local_2q"].source  # selective-pulse factor
    assert lit["readout.backaction"].status is Status.MISSING
    assert lit["qec.noise_model"].status is Status.TOY  # toy surface-code law


def test_inapplicable_aspects_are_marked(pipeline):
    _, _, sic = _dossier(pipeline, "sic/sic_vsi")
    _, _, ful = _dossier(pipeline, "fullerene/n15_c60_literature")
    assert ful["coh.memory_dephasing"].status is not Status.NA  # nuclear memory
    assert ful["interface.swap"].status is Status.NA
    assert sic["spin.zfs"].status is not Status.NA  # S = 3/2 V_Si


def test_dossier_cli(capsys):
    assert main(["--no-write", "dossier", "architecture=diamond/nv_literature"]) == 0
    out = capsys.readouterr().out
    assert "End-to-end score" in out and "## 3 coherence" in out
