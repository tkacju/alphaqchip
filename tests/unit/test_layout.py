"""AlphaChip-style layout agent: netlist, proxy, environment, baselines, PPO, verification."""

from __future__ import annotations

import itertools
import os
import signal
from pathlib import Path

import numpy as np
import pytest

torch = pytest.importorskip("torch")

from alphaqchip.architectures import build_candidate  # noqa: E402
from alphaqchip.cli.main import main  # noqa: E402
from alphaqchip.config import compose, load_architecture, load_config  # noqa: E402
from alphaqchip.layout.baselines import (  # noqa: E402
    affine_lattices,
    anneal,
    greedy_coupling,
    lattice_search,
)
from alphaqchip.layout.config import LayoutConfig  # noqa: E402
from alphaqchip.layout.env import META_FEATURES, PlacementEnv, metadata_vector  # noqa: E402
from alphaqchip.layout.model import PlacementPolicy  # noqa: E402
from alphaqchip.layout.netlist import (  # noqa: E402
    DATA,
    bfs_order,
    netlist_from_evaluation,
    rotated_surface_code,
)
from alphaqchip.layout.proxy import LayoutProxy  # noqa: E402
from alphaqchip.layout.train import GracefulStop, PPOTrainer, pretrain_encoder  # noqa: E402
from alphaqchip.layout.verify import apply_layout, layout_effect  # noqa: E402
from alphaqchip.workflows.evaluate_candidate import build_pipeline  # noqa: E402

TINY = {
    "ppo": {"iterations": 2, "envs": 4, "epochs": 1, "minibatches": 2},
    "pretrain": {"netlists": 2, "placements": 48, "epochs": 6, "batch_size": 16, "lr": 3e-3},
}


@pytest.fixture(scope="module")
def pipeline():
    cfg, _ = load_config([])
    return build_pipeline(cfg.physics, cfg.cost, cfg.scaling)


@pytest.fixture(scope="module")
def sic(pipeline):
    cand = build_candidate(load_architecture("sic/sic_vsi"))
    return cand, pipeline.evaluate(cand, n_samples=256, seed=1)


@pytest.fixture(scope="module")
def sic_inplane(sic):
    cand, ev = sic
    return netlist_from_evaluation(cand, ev, distance=3, field_direction=(1.0, 0.0, 0.0))


# ------------------------------------------------------------------ netlist
@pytest.mark.parametrize("d", [3, 5, 7])
def test_rotated_surface_code_counts(d):
    _, kinds, edges = rotated_surface_code(d)
    assert len(kinds) == 2 * d * d - 1
    assert (kinds == DATA).sum() == d * d
    assert len(edges) == 4 * (d - 1) ** 2 + 2 * 2 * (d - 1)  # interior faces + boundary faces
    assert np.all(kinds[edges[:, 0]] != DATA) and np.all(kinds[edges[:, 1]] == DATA)
    degree = np.bincount(edges.ravel(), minlength=len(kinds))
    assert set(degree[kinds != DATA]) <= {2, 4} and set(degree[kinds == DATA]) <= {2, 3, 4}


@pytest.mark.parametrize("d", [3, 5])
def test_netlist_matches_stim_up_to_symmetry(d):
    """Positions and couplings equal Stim's rotated_memory_z up to a symmetry of the square."""
    stim = pytest.importorskip("stim")
    circuit = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=1)
    coords = {q: np.array(c[:2]) / 2.0 for q, c in circuit.get_final_qubit_coordinates().items()}
    flat = list(circuit.flattened())
    final = [inst for inst in flat if inst.name == "M"][-1]
    data_q = {t.value for t in final.targets_copy()}
    pairs = set()
    for inst in flat:
        if inst.name == "CX":
            t = [x.value for x in inst.targets_copy()]
            pairs |= {frozenset(p) for p in zip(t[::2], t[1::2], strict=True)}
    pos, kinds, edges = rotated_surface_code(d)
    ours_edges = {frozenset(map(int, e)) for e in edges}
    centre_s = np.mean([coords[q] for q in data_q], axis=0)
    centre_o = pos[kinds == DATA].mean(axis=0)
    lookup = {tuple(np.round(p - centre_o, 3)): k for k, p in enumerate(pos)}
    matched = False
    for flip, quarter in itertools.product((1, -1), range(4)):
        c, s = np.cos(quarter * np.pi / 2), np.sin(quarter * np.pi / 2)
        m = np.array([[c, -s], [s, c]]) @ np.diag([1, flip])
        try:
            mapping = {
                q: lookup[tuple(np.round(m @ (coords[q] - centre_s), 3) + 0.0)]
                for q in {x for p in pairs for x in p}
            }
        except KeyError:
            continue
        kinds_ok = all((kinds[k] == DATA) == (q in data_q) for q, k in mapping.items())
        mapped = {frozenset(mapping[x] for x in p) for p in pairs}
        if kinds_ok and mapped == ours_edges:
            matched = True
            break
    assert matched


def test_bfs_order_places_a_partner_first():
    pos, kinds, edges = rotated_surface_code(5)
    order = bfs_order(len(kinds), edges, pos)
    assert sorted(order) == list(range(len(kinds)))
    seen = {int(order[0])}
    for node in order[1:]:
        partners = {int(b) for a, b in edges if a == node} | {int(a) for a, b in edges if b == node}
        assert partners & seen
        seen.add(int(node))


# ------------------------------------------------------------------ proxy
@pytest.mark.parametrize("option", ["sic/sic_vsi", "diamond/nv_literature"])
def test_proxy_matches_pipeline_on_regular_lattice(pipeline, option):
    cand = build_candidate(load_architecture(option))
    ev = pipeline.evaluate(cand, n_samples=512, seed=1)
    netlist = netlist_from_evaluation(cand, ev, crosstalk_suppression=0.0)
    m = LayoutProxy(netlist).evaluate_np(
        netlist.regular_positions(netlist.physics.reference_pitch_m)
    )
    assert m["J_edge_min"][0] == pytest.approx(netlist.physics.reference_coupling_hz, rel=1e-4)
    for key, tol in (("p_eff", 0.1), ("p_2q", 0.15), ("p_idle", 0.1)):
        assert m[key][0] == pytest.approx(ev.outputs[f"noise.{key}"].value, rel=tol), key


def test_crosstalk_channel_follows_the_law(sic_inplane):
    pos = sic_inplane.regular_positions(sic_inplane.physics.reference_pitch_m * 0.5)
    toy = LayoutProxy(sic_inplane.with_physics(crosstalk_suppression=1e-2)).evaluate_np(pos)
    idle = LayoutProxy(
        sic_inplane.with_physics(crosstalk_suppression=1e-2, crosstalk_channel="idle")
    ).evaluate_np(pos)
    none = LayoutProxy(sic_inplane.with_physics(crosstalk_suppression=0.0)).evaluate_np(pos)
    assert toy["p_crosstalk"][0] > 0 and none["p_crosstalk"][0] == 0
    w = sic_inplane.physics.weights
    gain_toy, gain_idle = toy["p_eff"][0] - none["p_eff"][0], idle["p_eff"][0] - none["p_eff"][0]
    assert gain_toy > gain_idle > 0  # the 2q weight is larger than the idle weight
    assert gain_toy / gain_idle == pytest.approx(
        w[1] * (1 - none["p_2q"][0]) / (w[4] * (1 - none["p_idle"][0])), rel=0.05
    )


def test_anisotropic_field_prefers_rotated_lattice(sic_inplane):
    proxy = LayoutProxy(sic_inplane)
    a = proxy.evaluate_np(sic_inplane.regular_positions(sic_inplane.physics.reference_pitch_m))
    b = proxy.evaluate_np(
        sic_inplane.regular_positions(sic_inplane.physics.reference_pitch_m, np.pi / 4)
    )
    # unrotated: every coupling at 45 deg to the field, |1 - 3 cos^2| = 1/2; rotated: >= 1
    assert a["J_edge_min"][0] / sic_inplane.physics.reference_coupling_hz == pytest.approx(0.5)
    assert b["J_edge_min"][0] / sic_inplane.physics.reference_coupling_hz == pytest.approx(1.0)
    assert b["cost"][0] < a["cost"][0]


# ------------------------------------------------------------------ environment
def test_env_rollout_respects_spacing_and_canvas(sic_inplane):
    env = PlacementEnv(sic_inplane)
    pos = env.random_rollout(8, torch.Generator().manual_seed(0))
    assert env.done and env.n_steps == sic_inplane.n_nodes - 1
    diff = pos[:, :, None, :] - pos[:, None, :, :]
    dist = torch.linalg.vector_norm(diff, dim=-1) + torch.eye(pos.shape[1]) * 1e9
    assert float(dist.min()) >= env.r_min - 1e-5
    assert float(pos.abs().max()) <= env.half_size
    first = sic_inplane.order[0]
    assert (
        torch.allclose(pos[:, first], pos[0, first]) and float(pos[0, first].abs().max()) < env.cell
    )
    assert len(metadata_vector(sic_inplane, env.grid, env.cell, env.j_norm)) == META_FEATURES


def test_policy_outputs_masked_logits(sic_inplane):
    env = PlacementEnv(sic_inplane)
    policy = PlacementPolicy()
    env.reset(3)
    with torch.no_grad():
        while not env.done:
            obs = env.observation()
            logits, value = policy(obs)
            assert logits.shape == (3, env.grid**2) and value.shape == (3,)
            assert torch.all(logits[~obs.mask] < -1e8)
            action = torch.distributions.Categorical(logits=logits).sample()
            assert bool(obs.mask.gather(1, action[:, None]).all())
            env.step(action)


# ------------------------------------------------------------------ baselines
def test_baselines_order(sic_inplane):
    env = PlacementEnv(sic_inplane)
    rng = np.random.default_rng(0)
    proxy = env.proxy
    regular = proxy.evaluate_np(
        sic_inplane.regular_positions(sic_inplane.physics.reference_pitch_m)
    )
    params, lattice, metrics = lattice_search(proxy, 256, 2, rng, bound=env.half_size)
    assert metrics["cost"] <= regular["cost"][0] + 1e-6
    assert np.abs(lattice).max() <= env.half_size
    one = affine_lattices(
        sic_inplane,
        torch.tensor([[params.scale, params.angle_rad, params.aspect, params.shear]]),
        env.r_min,
        proxy.device,
    )
    assert np.allclose(one[0].numpy(), lattice, atol=1e-5)
    greedy = proxy.evaluate_units(greedy_coupling(env)[None])["cost"]
    start = env.random_rollout(4, torch.Generator().manual_seed(1))
    random_cost = proxy.evaluate_units(start)["cost"]
    assert float(greedy) < float(random_cost.min())
    best, costs = anneal(proxy, start.numpy(), steps=200, rng=rng, bound=env.half_size)
    assert np.all(costs <= random_cost.numpy() + 1e-6)
    assert np.abs(best).max() <= env.half_size + 1e-6


# ------------------------------------------------------------------ training
def test_ppo_trains_checkpoints_and_resumes(sic_inplane, tmp_path):
    cfg = LayoutConfig.model_validate(TINY)
    trainer = PPOTrainer(
        cfg,
        [sic_inplane],
        ["sic"],
        torch.device("cpu"),
        seed=3,
        metrics_path=tmp_path / "metrics.jsonl",
        checkpoint_dir=tmp_path,
    )
    history = trainer.train()
    assert len(history) == 2 and (tmp_path / "latest.pt").is_file()
    assert np.isfinite(history[-1]["policy_loss"]) and "sic" in trainer.best
    resumed_cfg = LayoutConfig.model_validate({**TINY, "ppo": {**TINY["ppo"], "iterations": 3}})
    resumed = PPOTrainer(
        resumed_cfg,
        [sic_inplane],
        ["sic"],
        torch.device("cpu"),
        seed=99,
        metrics_path=tmp_path / "metrics.jsonl",
        checkpoint_dir=tmp_path,
    )
    resumed.load(tmp_path / "latest.pt")
    assert resumed.iteration == 2 and resumed.best == trainer.best
    for a, b in zip(resumed.policy.parameters(), trainer.policy.parameters(), strict=True):
        assert torch.equal(a, b)
    assert len(resumed.train()) == 1
    assert len((tmp_path / "metrics.jsonl").read_text().splitlines()) == 3
    stop = GracefulStop()
    stop.requested = True
    assert resumed.train(iterations=10, stop=stop) == []


def test_graceful_stop_on_signal():
    with GracefulStop() as stop:
        os.kill(os.getpid(), signal.SIGUSR1)
        assert stop.requested


def test_pretraining_reduces_loss_and_initialises_policy(sic_inplane):
    cfg = LayoutConfig.model_validate(TINY)
    checkpoint, history = pretrain_encoder(cfg, [sic_inplane], torch.device("cpu"), seed=0)
    assert history[-1]["val_mse"] < history[0]["val_mse"]
    trainer = PPOTrainer(cfg, [sic_inplane], ["sic"], torch.device("cpu"), seed=0)
    path = Path(__file__).parent / "_encoder_tmp.pt"
    try:
        torch.save(checkpoint, path)
        trainer.load_encoder(path)
    finally:
        path.unlink(missing_ok=True)
    state = checkpoint["encoder"]["gnn"]
    assert torch.equal(trainer.policy.gnn.state_dict()["inp.weight"], state["inp.weight"])


# ------------------------------------------------------------------ verification
def test_regular_layout_reproduces_the_design(pipeline, sic):
    cand, ev = sic
    netlist = netlist_from_evaluation(cand, ev, crosstalk_suppression=0.0)
    effect = layout_effect(netlist, netlist.regular_positions(netlist.physics.reference_pitch_m))
    assert effect.coupling_factor == pytest.approx(1.0, rel=1e-4)
    assert effect.area_ratio == pytest.approx(1.0) and effect.p_crosstalk == 0.0
    after = pipeline.evaluate(
        apply_layout(cand, effect, "regular"),
        n_samples=256,
        seed=1,
        common_random_numbers=ev.physics_hash,
    )
    for key in ("noise.p_eff", "noise.t_round", "coupling.link.strength"):
        assert after.outputs[key].value == pytest.approx(ev.outputs[key].value, rel=1e-4), key


def test_denser_layout_changes_the_pipeline(pipeline, sic, sic_inplane):
    cand, ev = sic
    env = PlacementEnv(sic_inplane)
    _, lattice, _ = lattice_search(env.proxy, 256, 2, np.random.default_rng(0), bound=env.half_size)
    effect = layout_effect(sic_inplane, lattice * sic_inplane.physics.reference_pitch_m)
    after = pipeline.evaluate(
        apply_layout(cand, effect, "lattice"),
        n_samples=256,
        seed=1,
        common_random_numbers=ev.physics_hash,
    )
    assert effect.coupling_factor > 1.0 and after.contains_toy
    assert after.outputs["noise.t_2q"].value < ev.outputs["noise.t_2q"].value
    assert after.outputs["noise.p_crosstalk"].value == pytest.approx(effect.p_crosstalk, rel=1e-6)


# ------------------------------------------------------------------ configuration and CLI
def test_base_yaml_matches_defaults():
    raw = compose(["layout=base"])["layout"]
    defaults = LayoutConfig().model_dump(mode="json")
    for key in ("name", "description"):
        raw.pop(key)
        defaults.pop(key)
    assert raw == defaults


@pytest.mark.parametrize("option", ["smoke", "anisotropic_sic", "default", "cluster"])
def test_layout_configs_validate(option):
    cfg, _ = load_config([f"layout={option}"])
    assert cfg.layout is not None and cfg.layout.designs


@pytest.mark.parametrize(
    "name",
    [
        "layout_smoke_cpu",
        "layout_pretrain_gpu",
        "layout_train_gpu",
        "layout_seeds_array",
        "layout_evaluate_circuit",
    ],
)
def test_layout_experiments_render(name, tmp_path):
    import shutil
    import subprocess

    from alphaqchip.hpc.slurm import render_sbatch

    cfg, _ = load_config([f"experiment={name}"])
    assert cfg.experiment is not None and cfg.experiment.status == "ready"
    script = render_sbatch(cfg.slurm)
    assert "alphaqchip --profile hpc layout" in script
    if name in ("layout_train_gpu", "layout_seeds_array"):
        assert "layout.resume=auto" in script and "--requeue" in script
        assert "scontrol requeue" in script and "--signal=USR1@600" in script
    if shutil.which("bash"):
        path = tmp_path / "job.sh"
        path.write_text(script)
        subprocess.run(["bash", "-n", str(path)], check=True)


def test_cli_layout_baselines_and_train(tmp_path, capsys):
    common = ["layout=smoke", f"paths.scratch={tmp_path}"]
    assert main(["--no-write", "layout", "baselines", *common]) == 0
    assert "| lattice |" in capsys.readouterr().out
    assert main(["--no-write", "layout", "train", *common]) == 0
    out = capsys.readouterr().out
    assert "Full pipeline with the layout" in out and "agent (greedy)" in out
    assert (tmp_path / "layout" / "smoke" / "latest.pt").is_file()


def test_designs_from_a_search_run(tmp_path):
    """The best designs of an architecture search are rebuilt exactly and laid out."""
    from alphaqchip.workflows.layout import build_tasks, designs_from_search

    results = tmp_path / "results"
    argv = [
        "search",
        "search=toy_heterogeneous",
        "search.population_size=10",
        "search.generations=0",
        "sampling.n_samples=16",
        "run.plot=false",
        f"paths.results={results}",
    ]
    assert main(argv) == 0
    run = next((results / "runs").iterdir())
    designs = designs_from_search(run, top=2)
    assert 1 <= len(designs) <= 2 and designs[0].label.startswith("search #1")
    cfg, _ = load_config(["layout=smoke", "layout.n_samples=16"])
    task = build_tasks(cfg, designs[:1], [3])[0]
    import pyarrow.parquet as pq

    rows = pq.read_table(run / "evaluations.parquet").to_pylist()
    hashes = {r["physics_hash"] for r in rows}
    assert task.candidate.physics_hash() in hashes  # the same design as in the search
    assert task.netlist.n_nodes == 17


def test_design_minimum_spacing_overrides_the_fraction():
    from alphaqchip.layout.config import LayoutDesign
    from alphaqchip.workflows.layout import build_tasks

    cfg, _ = load_config(["layout=smoke", "layout.n_samples=16"])
    design = LayoutDesign(architecture="fullerene/full_15n_c60", min_spacing="1.0 nm")
    task = build_tasks(cfg, [design], [3])[0]
    assert task.netlist.physics.min_spacing_m == pytest.approx(1.0e-9)
    env = PlacementEnv(task.netlist)
    assert env.r_min == pytest.approx(1.0e-9 / task.netlist.physics.reference_pitch_m)
