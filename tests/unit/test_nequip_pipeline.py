"""TOY N + C60 dataset and the NequIP adapter (config, commands; training is optional/slow)."""

import json
from pathlib import Path

import numpy as np
import pytest

from alphaqchip.atomistics import nequip_adapter
from alphaqchip.atomistics.datasets import (
    DatasetManifest,
    LabelMismatchError,
    LabelSource,
    check_label_consistency,
)


def test_toy_dataset_is_labelled_toy_and_samples_close_contacts(tmp_path: Path) -> None:
    pytest.importorskip("ase")
    from ase.io import read

    from alphaqchip.atomistics.toy_nc60 import write_toy_dataset

    paths = write_toy_dataset(tmp_path, seed=3, n_endohedral=4, n_exohedral=4, n_contact=4)
    frames = [a for k in ("train", "val", "test") for a in read(paths[k], ":")]
    assert len(frames) == 12
    assert all(a.pbc.all() and np.allclose(a.cell.lengths(), 20.0) for a in frames)
    assert all(a.get_chemical_symbols().count("N") == 1 for a in frames)
    assert {a.info["config_type"] for a in frames} == {"endohedral", "exohedral", "close_contact"}
    contacts = [a for a in frames if a.info["config_type"] == "close_contact"]
    assert min(a.get_distances(60, list(range(60)), mic=True).min() for a in contacts) < 1.4
    assert all(np.isfinite(a.get_forces()).all() for a in frames)
    manifest = DatasetManifest.model_validate(json.loads(paths["manifest"].read_text()))
    assert manifest.labels.method == "empirical_potential" and manifest.provenance.contains_toy
    dft = manifest.model_copy(
        update={"name": "dft", "labels": LabelSource(method="dft", code="CP2K", functional="PBE")}
    )
    with pytest.raises(LabelMismatchError):
        check_label_consistency([manifest, dft])  # toy labels never mix with DFT


def test_training_config_for_installed_format(tmp_path: Path) -> None:
    files = {k: tmp_path / f"{k}.extxyz" for k in ("train", "val", "test")}
    cfg = nequip_adapter.training_config(**files, species=["C", "N"], max_epochs=7)
    assert cfg["data"]["_target_"] == "nequip.data.datamodule.ASEDataModule"
    assert Path(cfg["data"]["train_file_path"]).is_absolute()
    assert cfg["trainer"]["max_epochs"] == 7 and cfg["run"] == ["train", "test"]
    model = cfg["training_module"]["model"]
    assert model["_target_"] == "nequip.model.NequIPGNNModel"
    assert model["pair_potential"]["_target_"] == "nequip.nn.pair_potential.ZBL"
    no_zbl = nequip_adapter.training_config(
        train=files["train"], val=files["val"], species=["C", "N"], zbl=False
    )
    assert "pair_potential" not in no_zbl["training_module"]["model"]
    assert no_zbl["run"] == ["train"] and "test_file_path" not in no_zbl["data"]
    path = nequip_adapter.write_training_config(
        tmp_path / "cfg" / "nc60.yaml", **files, species=["C", "N"]
    )
    command = nequip_adapter.training_command(path, ["hydra.run.dir=out"])
    if nequip_adapter.version() is None or nequip_adapter._version_tuple() >= (0, 7):
        assert command[:5] == ["nequip-train", "-cp", str(path.parent.resolve()), "-cn", "nc60"]
        assert command[-1] == "hydra.run.dir=out"


@pytest.mark.slow
@pytest.mark.optional
def test_nequip_smoke_test_trains_and_predicts(tmp_path: Path) -> None:
    """Full chain with NequIP installed: data -> train -> ASE calculator -> MD (no compile)."""
    pytest.importorskip("nequip")
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "nequip_smoke_test", Path(__file__).parents[2] / "scripts" / "nequip_smoke_test.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    out = tmp_path / "smoke"
    module.main(["--out", str(out), "--epochs", "3", "--md-steps", "5", "--skip-compile"])
    report = json.loads((out / "smoke_report.json").read_text())
    assert report["nequip"] == nequip_adapter.version()
    assert np.isfinite(report["checkpoint"]["force_mae_eV_per_A"])
    assert abs(report["checkpoint"]["md"]["total_energy_drift_eV"]) < 1.0
