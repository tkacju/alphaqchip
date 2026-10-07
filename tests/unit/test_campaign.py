"""Discovery campaign: workload planner routing and an end-to-end smoke campaign."""

from __future__ import annotations

import pytest

from alphaqchip.campaign.config import CampaignConfig
from alphaqchip.campaign.planner import RESOLVERS, Resource, gaps, plan
from alphaqchip.campaign.run import _platforms, constrained_fronts
from alphaqchip.cli.main import main
from alphaqchip.config import compose, load_config
from alphaqchip.dossier import REGISTRY, AspectResult, Status
from alphaqchip.optimization.objectives import Objective


def _results(statuses: dict[str, Status]) -> list[AspectResult]:
    return [AspectResult(a, statuses.get(a.id, Status.SOURCED)) for a in REGISTRY]


def test_gaps_are_critical_weak_aspects():
    results = _results(
        {"coh.bath": Status.TOY, "spin.g": Status.TOY, "readout.error": Status.MISSING}
    )
    ids = {g.aspect.id for g in gaps(results)}
    assert ids == {"coh.bath", "readout.error"}  # spin.g is not critical


def test_planner_routes_gaps_to_resources():
    results = _results(
        {
            "qec.noise_model": Status.TOY,
            "spin.hyperfine": Status.TOY,
            "readout.error": Status.TOY,
            "coh.bath": Status.TOY,
        }
    )
    tasks = {t.resolver.name: t for t in plan([("d1", results), ("d2", results)], CampaignConfig())}
    assert "qec.noise_model" in tasks["circuit_qec"].aspects
    assert tasks["circuit_qec"].designs == ["d1", "d2"]  # merged across designs
    assert "readout.error" in tasks["measurement"].aspects
    assert tasks["measurement"].resolver.resource is Resource.LAB
    dft = tasks["dft_hyperfine"]
    # a cluster job, whatever is installed here (CI has no PySCF)
    assert dft.resolver.resource is Resource.HPC and dft.status == "needs HPC"
    qpu = tasks["qpu_chemistry"]  # the QPU route stays visible but never runs
    assert qpu.resolver.resource is Resource.TSGP_QPU and qpu.status == "no backend"
    assert "coh.bath" in (tasks.get("cce_bath") or tasks["measurement"]).aspects


def test_hpc_jobs_are_ready_to_submit_on_a_cluster():
    cfg = CampaignConfig.model_validate({"resources": {"hpc": True}})
    tasks = {
        t.resolver.name: t for t in plan([("d", _results({"spin.hyperfine": Status.TOY}))], cfg)
    }
    assert tasks["dft_hyperfine"].status == "to submit (HPC)"


def test_constrained_fronts_put_feasible_designs_first():
    objectives = [
        Objective(name="cost", quantity="cost.total", scale="log10"),
        Objective(name="credible", quantity="scale.credible_path", direction="maximize"),
    ]

    def row(cost: float, credible: float, violation: float) -> dict:
        return {
            "objective.cost": cost,
            "objective.credible": credible,
            "total_violation": violation,
        }

    rows = [
        row(10.0, 0.5, 0.0),  # feasible, Pareto-optimal
        row(1.0, 0.9, 2.0),  # infeasible but better objectives: still after the feasible
        row(100.0, 0.4, 0.0),  # feasible, dominated by the first
        row(1.0, 0.9, 5.0),  # same objectives, more violation: dominated by the second
        row(1000.0, 0.1, 0.5),  # far worse objectives, close to feasible: own trade-off
    ]
    fronts = constrained_fronts(rows, objectives).tolist()
    assert fronts[0] == 0 and fronts[2] == 1
    assert fronts[1] == fronts[4] == 2  # infeasible trade-offs share the first infeasible front
    assert fronts[3] == 3


def test_platforms_of_a_design_come_from_its_roles():
    row = {
        "var.roles.memory": "fullerene_lit.nuclear",
        "var.roles.processor": "fullerene_lit",
        "var.roles.readout": "diamond_lit",
        "var.interface.distance": 1.2,
    }
    assert _platforms(row) == {"fullerene_lit", "diamond_lit"}


def test_cluster_jobs_do_not_depend_on_local_packages(monkeypatch):
    import importlib.util

    real = importlib.util.find_spec

    def without_pyscf(name, *args, **kwargs):
        return None if name == "pyscf" else real(name, *args, **kwargs)

    monkeypatch.setattr(importlib.util, "find_spec", without_pyscf)
    results = _results({"spin.hyperfine": Status.TOY})
    tasks = {t.resolver.name: t for t in plan([("d", results)], CampaignConfig())}
    assert tasks["dft_hyperfine"].status == "needs HPC"


def test_every_critical_aspect_has_a_resolver():
    for aspect in REGISTRY:
        if aspect.critical:
            assert any(r.handles(aspect.id) for r in RESOLVERS), aspect.id


def test_campaign_configs_match_defaults():
    raw = compose(["campaign=base"])["campaign"]
    defaults = CampaignConfig().model_dump(mode="json")
    for key in ("name", "description"):
        raw.pop(key)
        defaults.pop(key)
    assert raw == defaults
    for option in ("smoke", "room_temperature"):
        cfg, _ = load_config([f"campaign={option}"])
        assert (
            cfg.campaign is not None and cfg.campaign.screen.search == "room_temperature_discovery"
        )
    cfg, _ = load_config(["campaign=real_data"])
    assert cfg.campaign is not None and cfg.campaign.screen.search == "room_temperature_real_data"
    assert set(cfg.campaign.select.platforms) == {"diamond_lit", "fullerene_lit"}


@pytest.mark.slow
def test_campaign_smoke_end_to_end(tmp_path, capsys):
    argv = [
        "--no-write",
        "campaign",
        "run",
        "campaign=smoke",
        "campaign.select.top_k=2",
        "campaign.escalate.n_samples=32",
        f"paths.results={tmp_path}",
    ]
    assert main(argv) == 0
    out = capsys.readouterr().out
    assert "## Finalists" in out and "## Workload plan" in out
    assert "circuit-level QEC" in out and "TSGP QPU" in out
    assert "| front |" in out and "constrained Pareto fronts" in out
    # the screen writes where the campaign was told to, not to the default results path
    assert list(tmp_path.glob("runs/*-search-campaign-smoke-*/evaluations.parquet"))


def test_campaign_plan_only(tmp_path, capsys):
    argv = [  # with run records: report, summary and one dossier per finalist
        "campaign",
        "plan",
        "campaign=smoke",
        "campaign.select.top_k=2",
        "campaign.escalate.n_samples=32",
        f"paths.results={tmp_path}",
    ]
    assert main(argv) == 0
    out = capsys.readouterr().out
    assert "plan only" in out and "needs data" in out
    (run,) = tmp_path.glob("runs/*-campaign-plan-smoke-*")
    assert (run / "report.md").is_file() and (run / "campaign.json").is_file()
    assert sorted(p.name for p in (run / "dossiers").iterdir()) == [
        "01.json",
        "01.md",
        "02.json",
        "02.md",
    ]
    import json

    summary = json.loads((run / "campaign.json").read_text())
    assert summary["executed"] is False and summary["campaign"]["name"] == "smoke"
    task = summary["tasks"][0]
    assert {"title", "representation", "resource", "status", "cost", "outcome"} <= set(task)
    finalist = summary["finalists"][0]
    dossier = json.loads((run / finalist["dossier"]).read_text())
    assert dossier["aspects"] and {"id", "layer", "status"} <= set(dossier["aspects"][0])
    assert finalist["score"]["critical"] == dossier["score"]["critical"] > 0
    assert summary["data_needs"] and summary["data_needs"][0]["designs"] >= 1


@pytest.mark.parametrize(
    "name", ["discovery_screen_array", "discovery_campaign_cpu", "dft_hyperfine_nc60"]
)
def test_discovery_experiments_render(name, tmp_path):
    import shutil
    import subprocess

    from alphaqchip.hpc.slurm import render_sbatch

    cfg, _ = load_config([f"experiment={name}"])
    assert cfg.experiment is not None and cfg.experiment.status == "ready"
    script = render_sbatch(cfg.slurm)
    if name.startswith("discovery_"):  # shards and campaign share the tag
        assert ': "${DISCOVERY_TAG:?' in script and "$DISCOVERY_TAG-shard" in script
    if shutil.which("bash"):
        path = tmp_path / "job.sh"
        path.write_text(script)
        subprocess.run(["bash", "-n", str(path)], check=True)


def test_resolver_failures_never_show_credentials(monkeypatch):
    from alphaqchip.campaign.run import LocalResolvers

    secret = "test-value-not-a-real-credential-0123"
    monkeypatch.setenv("ALPHAQCHIP_TEST_API_KEY", secret)

    class Failing(LocalResolvers):
        def circuit_qec(self, f):
            raise RuntimeError(f"backend refused {secret}")

    text = Failing.__new__(Failing).run("circuit_qec", None)
    assert text.startswith("failed: RuntimeError") and secret not in text


def test_dft_note_compares_the_calibrated_hyperfine_with_measurement(tmp_path):
    import json

    from alphaqchip.architectures import build_candidate
    from alphaqchip.campaign.run import Finalist, _dft_note
    from alphaqchip.config import load_architecture

    option = "fullerene/n15_c60_literature"
    f = Finalist("#1", option, {}, None, {}, "")
    f.candidate = build_candidate(load_architecture(option))
    assert _dft_note(f, tmp_path).startswith("job: ")  # nothing computed yet
    dft = tmp_path / "dft"
    dft.mkdir()
    method = "UKS TEST"
    (dft / "n_atom_x.json").write_text(json.dumps({"a_iso_mhz": 10.0, "method": method}))
    (dft / "n_c60_x.json").write_text(
        json.dumps({"a_iso_mhz": 11.0, "converged": True, "method": method})
    )
    note = _dft_note(f, tmp_path)  # 11 / 10 * 10.4509 = 11.5 MHz, -27 % vs 15.8 MHz
    assert "11.5 MHz calibrated" in note and "-27%" in note and "not validated" in note
