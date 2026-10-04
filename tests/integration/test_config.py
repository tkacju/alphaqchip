import pytest

from alphaqchip.config import ConfigError, compose, list_options, load_config
from alphaqchip.core.enums import OptimizationTarget
from tests.conftest import CONFIG_DIR


def test_default_composition() -> None:
    cfg, raw = load_config([], "local", CONFIG_DIR)
    assert cfg.profile == "local"
    assert cfg.architecture.builder == "endohedral_fullerene_site"
    assert cfg.search.name == "toy_room_temperature"
    assert cfg.search.target is OptimizationTarget.SCALABLE_ARCHITECTURE  # the ultimate target
    assert set(cfg.search.targets) == set(OptimizationTarget)
    assert {o.name for o in cfg.search.objectives if o.role == "primary"} >= {
        "physical_qubits_per_logical_at_scale",
        "cost_per_logical_qubit_at_scale",
        "resource_scaling_exponent",
    }
    logical = cfg.search.target_objectives(OptimizationTarget.LOGICAL_QUBIT)
    assert {o.name for o in logical} >= {"logical_error_rate", "cost_per_logical_qubit", "area"}
    names = {c.name for c in cfg.search.constraints}
    assert {"no_cryogenics", "threshold_at_scale", "module_io_at_scale"} <= names
    assert "logical_error_target" not in names  # fixed-distance check belongs to logical_qubit
    assert raw["physics"]["qec"]["threshold"] == pytest.approx(0.01)


def test_cli_style_overrides() -> None:
    cfg, _ = load_config(
        ["architecture=sic/sic_vsi", "temperature=77", "sampling.n_samples=64"], "local", CONFIG_DIR
    )
    assert cfg.architecture.builder == "sic_defect_site"
    assert cfg.scenario_temperature().magnitude("K") == pytest.approx(77.0)  # type: ignore[union-attr]
    assert cfg.sampling.n_samples == 64
    cfg2, _ = load_config(["temperature='300 K'"], "local", CONFIG_DIR)
    assert cfg2.scenario_temperature().magnitude("K") == pytest.approx(300.0)  # type: ignore[union-attr]


def test_inherited_architecture_options() -> None:
    cfg, _ = load_config(["architecture=fullerene/full_15n_12c60"], "local", CONFIG_DIR)
    assert cfg.architecture.params["cage_carbon13_fraction"] == pytest.approx(1e-4)
    assert cfg.architecture.params["endohedral"]["mass_number"] == 15


def test_experiment_overrides_profile_and_slurm_spec() -> None:
    cfg, _ = load_config(["experiment=nequip_fullerene"], "local", CONFIG_DIR)
    assert cfg.experiment is not None and cfg.experiment.status == "requires_data"
    assert cfg.slurm.gpus_per_node == 1 and cfg.slurm.gpu_type is None
    assert any("nequip-train" in c for c in cfg.slurm.command)


def test_hpc_profile_requires_environment(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("ALPHAQCHIP_DATA", raising=False)
    with pytest.raises(Exception, match="ALPHAQCHIP_DATA"):
        compose([], "hpc", CONFIG_DIR)
    monkeypatch.setenv("ALPHAQCHIP_DATA", "/tmp/data")
    cfg, _ = load_config([], "hpc", CONFIG_DIR)
    assert cfg.sampling.n_samples == 4096 and cfg.physics.early_stop


def test_invalid_config_is_reported() -> None:
    with pytest.raises(ConfigError):
        load_config(["search.strategy=simulated_annealing"], "local", CONFIG_DIR)


def test_list_options() -> None:
    assert "fullerene/full_15n_c60" in list_options("architecture", CONFIG_DIR)
    assert {"toy_comparison", "toy_room_temperature", "toy_mobo"} <= set(
        list_options("search", CONFIG_DIR)
    )
