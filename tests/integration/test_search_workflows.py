"""End-to-end search workflows on small budgets (toy physics, CPU only)."""

from pathlib import Path

import numpy as np
import pytest

from alphaqchip.config import load_config
from alphaqchip.data.store import ResultsDatabase, RunStore, read_table
from alphaqchip.workflows.search import SearchRunner
from tests.conftest import CONFIG_DIR

SMALL = ["sampling.n_samples=32", "search.population_size=8", "search.keep_samples=true"]


def _runner(overrides: list[str], store: RunStore | None) -> SearchRunner:
    cfg, _ = load_config(overrides, "local", CONFIG_DIR)
    return SearchRunner(cfg, profile="local", config_dir=CONFIG_DIR, store=store)


def test_toy_comparison_end_to_end(tmp_path: Path) -> None:
    store = RunStore(tmp_path, "search", "demo")
    runner = _runner(
        ["search=toy_comparison", "search.distances=[3,9]", "sampling.n_samples=64"], store
    )
    outcome = runner.write(runner.run(), plot=False)
    assert len(outcome.final) == 7 * 2
    assert outcome.contains_toy
    assert "TOY / NOT EXPERIMENTAL DATA" in outcome.report
    assert "trade-off view, not a ranking" in outcome.report
    sc = [p for p in outcome.final if "Superconducting" in p.evaluation.candidate_name]
    assert sc and all(
        not p.feasible for p in sc
    )  # cryogenic reference violates the 300 K constraint
    rows = read_table(store.path / "evaluations.parquet")
    assert len(rows) == 14 and all(r["contains_toy"] for r in rows)
    pareto = read_table(store.path / "pareto.parquet")
    assert {"rank", "pareto_feasible", "p_nondominated"} <= set(pareto[0])
    assert (store.path / "candidates.jsonl").read_text().count("\n") == 14


def test_nsga2_checkpoint_resume_is_exact(tmp_path: Path) -> None:
    first = RunStore(tmp_path, "search", "part1")
    _runner([*SMALL, "search.generations=2"], first).run()
    assert (first.path / "checkpoint.json").exists()

    resumed_store = RunStore(tmp_path, "search", "resumed")
    resumed = _runner(
        [*SMALL, "search.generations=4", f"run.resume='{first.path}'"], resumed_store
    ).run()
    straight = _runner(
        [*SMALL, "search.generations=4"], RunStore(tmp_path, "search", "straight")
    ).run()

    assert [p.genome.key for p in resumed.final] == [p.genome.key for p in straight.final]
    np.testing.assert_array_equal(resumed.ranks, straight.ranks)


def test_mobo_and_random_strategies(tmp_path: Path) -> None:
    mobo = _runner(
        [
            "search=toy_mobo",
            "sampling.n_samples=16",
            "search.n_initial=8",
            "search.iterations=2",
            "search.batch_size=4",
            "search.pool_size=64",
        ],
        None,
    ).run()
    assert len(mobo.points) == 8 + 2 * 4
    rnd = _runner(
        ["search.strategy=random", "+search.budget=10", "sampling.n_samples=16"], None
    ).run()
    assert len(rnd.points) <= 10 and rnd.p_nondominated is not None


def test_results_database_queries(tmp_path: Path) -> None:
    pytest.importorskip("duckdb")
    store = RunStore(tmp_path, "search", "db")
    runner = _runner(
        ["search=toy_comparison", "search.distances=[3]", "sampling.n_samples=16"], store
    )
    runner.write(runner.run(), plot=False)
    db = ResultsDatabase(tmp_path)
    (count,) = db.query("SELECT count(*) FROM evaluations")[0]
    assert count == 7
    families = {r[0] for r in db.query("SELECT DISTINCT family FROM evaluations")}
    assert "endohedral_fullerene" in families


def test_parallel_workers_reproduce_the_serial_search() -> None:
    """Candidate draws depend only on the candidate, so any worker count gives the same run."""
    overrides = ["search=toy_heterogeneous", "search.population_size=12", "search.generations=1"]
    traces = []
    for workers in (1, 2):
        cfg, _ = load_config([*overrides, f"search.workers={workers}"], "local", CONFIG_DIR)
        outcome = SearchRunner(cfg, config_dir=CONFIG_DIR).run()
        traces.append([(p.genome.key, p.candidate_id, list(p.F)) for p in outcome.points])
    assert traces[0] == traces[1]
    assert len(traces[0]) >= 12


def _same(a: object, b: object) -> bool:
    if isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b):
        return True
    return a == b


def test_compacting_the_archive_changes_no_result(tmp_path: Path, monkeypatch) -> None:
    """Archived designs keep their row and the report outputs only (memory): tables, final
    set and report are those of a run that keeps every evaluation."""
    overrides = ["search=toy_heterogeneous", "search.population_size=12", "search.generations=3"]
    compact_store = RunStore(tmp_path, "search", "compact")
    compact = _runner(overrides, compact_store)
    outcome = compact.write(compact.run(), plot=False)
    compacted = [p for p in outcome.points if p.row is not None]
    assert compacted and all(len(p.evaluation.outputs) < 50 for p in compacted)

    monkeypatch.setattr(SearchRunner, "_compact", lambda self, points: None)
    full_store = RunStore(tmp_path, "search", "full")
    full = _runner(overrides, full_store)
    reference = full.write(full.run(), plot=False)

    assert outcome.report == reference.report
    for name, key in (("evaluations.parquet", "genome_key"), ("pareto.parquet", "candidate_id")):
        rows = sorted(read_table(compact_store.path / name), key=lambda r: r[key])
        expected = sorted(read_table(full_store.path / name), key=lambda r: r[key])
        assert len(rows) == len(expected) > 0
        for r, e in zip(rows, expected, strict=True):
            assert r.keys() == e.keys()
            assert all(_same(r[k], e[k]) for k in r), name
