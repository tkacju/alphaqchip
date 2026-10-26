"""Tests of the standalone E1 analysis package (Experimental Gate 0, WS2).

They cover:
- independence from AlphaQChip;
- the frozen criteria hash;
- the raw-data schema;
- the outcome of every synthetic scenario: false protection must never pass;
- the saturation pitfall the matched design avoids;
- the profile bound;
- the drift gate;
- the power model against Monte Carlo;
- the command line.
"""

from __future__ import annotations

import ast
import json
import math
import os
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from e1_analysis import criteria as crit
from e1_analysis.analyze import analyze
from e1_analysis.fit import fit_complex_decay, profile_gamma_bounds
from e1_analysis.model import Truth
from e1_analysis.power import READOUTS, Prediction, evaluate
from e1_analysis.schema import Dataset, read, validate, write
from e1_analysis.simulate import default_design_for, grids_from_pilot, scenario, simulate

PKG = Path(__file__).resolve().parents[2] / "src" / "e1_analysis"
ALLOWED = {"__future__", "argparse", "ast", "csv", "dataclasses", "hashlib", "json", "math",
           "pathlib", "sys", "typing", "collections", "numpy", "scipy", "e1_analysis"}


def _dataset(name: str, seed: int = 3, **kw: object) -> Dataset:
    cri, h = crit.load()
    design = default_design_for("flip", cri["predictions"]["flip"]["gamma_sq_per_rep"])
    return simulate(design, scenario(name), seed=seed, criteria_sha256=h, **kw)  # type: ignore[arg-type]


def test_package_imports_nothing_from_alphaqchip() -> None:
    for f in PKG.glob("*.py"):
        tree = ast.parse(f.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                names = [node.module or ""]
            else:
                continue
            for n in names:
                assert n.split(".")[0] in ALLOWED, f"{f.name} imports {n}"


def test_criteria_hash_is_frozen_and_canonical() -> None:
    res = crit.verify()
    assert res["matches_sidecar"], res
    obj, h = crit.load()
    # formatting does not change the hash; content does
    assert crit.sha256_of(json.loads(json.dumps(obj, indent=4))) == h
    assert crit.sha256_of({**obj, "version": "1.1"}) != h


def test_schema_roundtrip_and_validation(tmp_path: Path) -> None:
    ds = _dataset("protected")
    write(ds, tmp_path / "d")
    back = read(tmp_path / "d")
    assert back.records == ds.records and back.manifest == ds.manifest
    assert validate(back) == []
    recs = list(ds.records)
    i_ref = next(i for i, r in enumerate(recs) if r.sequence == "ref_dark" and r.run == 0)
    i_sig = next(i for i, r in enumerate(recs) if r.sequence == "sq")
    broken = [r for i, r in enumerate(recs) if i not in (i_ref, i_sig)]
    broken.append(replace(recs[i_sig], n_rep=recs[i_sig].n_rep + 2))
    errs = validate(Dataset(ds.manifest, tuple(broken)))
    assert any("references required" in e for e in errs)
    assert any("not in the frozen" in e for e in errs)
    assert any("incomplete phase cycle" in e for e in errs)
    assert validate(Dataset({**ds.manifest, "protocol": "both"}, ds.records))


@pytest.mark.parametrize(("name", "t1", "t3"), [
    ("protected", "PASS", "PASS"),
    ("unprotected", "FAIL", "FAIL"),
    ("background", "PASS", "PASS"),
    ("spurious", "INCONCLUSIVE", "INCONCLUSIVE"),
    ("intrinsic", "PASS", "PASS"),
])
def test_scenarios_give_the_pre_registered_outcomes(name: str, t1: str, t3: str) -> None:
    rep = analyze(_dataset(name), resamples=50)
    assert rep["criteria"]["pre_registered"]
    assert rep["tests"]["T1_protection"]["outcome"] == t1, rep["tests"]
    assert rep["tests"]["T3_model"]["outcome"] == t3, rep["tests"]
    if name == "spurious":  # false protection is blocked by the RF-off control
        assert not rep["gates"]["G1_rf_off"]["pass"]
    if name == "background":  # the offset is measured and cancelled, never used
        assert rep["gates"]["G2_receiver_alternation"]["background_reported"] == \
            pytest.approx(0.08, abs=0.03)


def test_false_protection_never_passes_over_seeds() -> None:
    for seed in range(4):
        for name in ("unprotected", "spurious"):
            rep = analyze(_dataset(name, seed=100 + seed), resamples=0)
            assert rep["tests"]["T1_protection"]["outcome"] != "PASS", (name, seed)


def test_naive_matched_exposure_ratio_saturates() -> None:
    """At a common exposure the SQ coherence is gone; its fractional loss saturates at 1, and
    the ratio of fractional losses fails T1 although the rate ratio is ~0.01."""
    t = Truth()
    n = 20_000
    loss_zq = 1 - math.exp(-t.gamma_zq_on * n)
    loss_sq = 1 - math.exp(-t.gamma_sq_on * n)
    assert loss_sq > 0.999
    assert loss_zq / loss_sq > 0.1 > t.gamma_zq_on / t.gamma_sq_on


def test_fit_is_unbiased_and_allows_negative_rates() -> None:
    rng = np.random.default_rng(5)
    n = np.array(grids_from_pilot(1.4e-3)["sq"], dtype=float)
    est = []
    for _ in range(200):
        z = 0.7 * np.exp(-1.4e-3 * n) * np.exp(0.3j)
        x = z.real + rng.normal(0, 0.02, n.size)
        y = z.imag + rng.normal(0, 0.02, n.size)
        est.append(fit_complex_decay(n, x, y, np.full(n.size, 4e-4), np.full(n.size, 4e-4)))
    g = np.array([f.gamma for f in est])
    se = np.mean([f.gamma_se for f in est])
    assert np.mean(g) == pytest.approx(1.4e-3, rel=0.02)
    assert np.std(g) == pytest.approx(se, rel=0.2)
    flat = fit_complex_decay(n, [0.5, 0.52, 0.49, 0.51, 0.5], [0.0] * 5, [1e-4] * 5, [1e-4] * 5)
    assert abs(flat.gamma) < 3 * flat.gamma_se  # zero decay is estimated, not clipped


def test_profile_bound_covers_a_coherence_dead_before_the_first_point() -> None:
    n = [0, 1410, 2820, 5640, 11280]
    x = [0.58, 0.003, -0.01, 0.006, 0.0]
    _, lo, hi = profile_gamma_bounds(n, x, [0.0] * 5, [4e-4] * 5, [4e-4] * 5)
    assert math.isfinite(lo) and lo > 1e-3 and math.isinf(hi)


def test_drift_gate_detects_a_count_rate_drift() -> None:
    rep = analyze(_dataset("protected", drift=0.4), resamples=0)
    assert not rep["gates"]["G6_drift"]["pass"]
    assert rep["tests"]["T1_protection"]["outcome"] == "INCONCLUSIVE"


def test_modified_criteria_are_not_pre_registered(tmp_path: Path) -> None:
    obj, _ = crit.load()
    obj["tests"]["T1_protection"]["threshold"] = 0.5
    f = tmp_path / "e1_criteria_v1.json"
    f.write_text(json.dumps(obj))
    rep = analyze(_dataset("protected"), criteria_path=f, resamples=0)
    assert rep["criteria"]["pre_registered"] is False


def test_power_model_matches_monte_carlo() -> None:
    cri, _ = crit.load()
    pr = cri["predictions"]["flip"]
    design = default_design_for("flip", pr["gamma_sq_per_rep"])
    t = Truth(gamma_zq_on=pr["zq_backaction_per_rep"], gamma_zq_off=0.0,
              gamma_sq_on=pr["gamma_sq_per_rep"], gamma_sq_off=0.0)
    rs = []
    for seed in range(16):
        ds = simulate(design, t, seed=500 + seed, criteria_sha256="x")
        rs.append(analyze(ds, resamples=0)["estimands"]["R"])
    pred = evaluate(design, Prediction(gamma_zq_on=t.gamma_zq_on, gamma_zq_off=0.0,
                                       gamma_sq_on=t.gamma_sq_on, gamma_sq_off=0.0),
                    READOUTS["averaged"])
    assert np.mean(rs) == pytest.approx(pred["R"], abs=3 * pred["R_se"] / 4)  # 3 SEM
    assert np.std(rs, ddof=1) == pytest.approx(pred["R_se"], rel=0.4)


def test_command_line(tmp_path: Path) -> None:
    env = {**os.environ, "PYTHONPATH": str(PKG.parent)}
    out = tmp_path / "ds"
    r = subprocess.run([sys.executable, "-m", "e1_analysis", "simulate", "--out", str(out),
                        "--scenario", "protected", "--seed", "4"], env=env, capture_output=True,
                       text=True, check=True)
    assert "SYNTHETIC" in r.stdout
    r = subprocess.run([sys.executable, "-m", "e1_analysis", "analyze", str(out), "--json",
                        str(tmp_path / "rep.json")], env=env, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rep = json.loads((tmp_path / "rep.json").read_text())
    assert rep["synthetic"] is True and "T1_protection" in rep["tests"]
    r = subprocess.run([sys.executable, "-m", "e1_analysis", "verify-criteria"], env=env,
                       capture_output=True, text=True)
    assert r.returncode == 0 and '"matches_sidecar": true' in r.stdout


def test_partner_package_runs_without_the_repository(tmp_path: Path) -> None:
    """The exported tarball, unpacked alone, verifies its criteria and analyses its example
    dataset: no AlphaQChip code is needed."""
    import tarfile

    root = PKG.parents[1]
    out = tmp_path / "pkg.tar.gz"
    env = {**os.environ, "PYTHONPATH": str(root / "src")}
    subprocess.run([sys.executable, str(root / "scripts" / "gate0_export_e1_package.py"),
                    "--out", str(out)], env=env, check=True, capture_output=True)
    with tarfile.open(out) as tf:
        tf.extractall(tmp_path / "x", filter="data")
    pkg = tmp_path / "x" / "e1_partner_package"
    assert not any(p.name.startswith("alphaqchip") for p in pkg.rglob("*"))
    clean = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    clean["PYTHONPATH"] = str(pkg)
    r = subprocess.run([sys.executable, "-m", "e1_analysis", "verify-criteria"], env=clean,
                       capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    r = subprocess.run([sys.executable, "-m", "e1_analysis", "analyze",
                        str(pkg / "example_dataset")], env=clean, capture_output=True, text=True,
                       cwd=tmp_path)
    assert r.returncode == 0, r.stderr
    assert "T1_protection | **PASS**" in r.stdout
