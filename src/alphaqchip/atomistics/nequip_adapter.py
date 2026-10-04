"""NequIP adapter (optional: ``pip install -e ".[nequip]"``).

Tested with nequip 0.19.1 (torch 2.14, Lightning 2.6) on 2026-10-04 by the TOY
N + C60 smoke test ``scripts/nequip_smoke_test.py``. NequIP 0.7+ trains from
Hydra configs (``nequip-train -cp <dir> -cn <name>``), packages models with
``nequip-package`` and compiles them with ``nequip-compile``; 0.6.x used a flat
YAML file and ``nequip-deploy``. The adapter

* writes a training config for ASE-readable datasets (energies and forces,
  optional ZBL short-range term) in the 0.7+ format,
* builds the training command for the installed version,
* loads a model as an ASE calculator: compiled models through
  ``from_compiled_model``; checkpoints (``.ckpt``) and packages (``.zip``)
  through NequIP's ``_from_saved_model`` (eager mode: fine for tests and
  validation, slow for production MD - compile first).

It fails loudly instead of guessing when an API it relies on is missing.
"""

from __future__ import annotations

from collections.abc import Sequence
from importlib import metadata
from pathlib import Path
from typing import Any

import yaml

TESTED_VERSION = "0.19.1"
_SAVED_MODEL_SUFFIXES = (".ckpt", ".zip")


def is_available() -> bool:
    try:
        import nequip  # noqa: F401
    except ImportError:
        return False
    return True


def version() -> str | None:
    try:
        return metadata.version("nequip")
    except metadata.PackageNotFoundError:
        return None


def _version_tuple() -> tuple[int, ...]:
    v = version() or TESTED_VERSION
    return tuple(int(x) for x in v.split(".")[:2] if x.isdigit())


def calculator_class() -> Any:
    """``NequIPCalculator`` from its current location (``nequip.integrations.ase`` in 0.19)."""
    if not is_available():
        raise ImportError('NequIP is not installed: pip install -e ".[nequip]"')
    try:
        from nequip.integrations.ase import NequIPCalculator
    except ImportError:  # releases before the move
        from nequip.ase import NequIPCalculator
    return NequIPCalculator


def load_calculator(model_path: str | Path, *, device: str = "cpu", **kwargs: Any) -> Any:
    """ASE calculator for a compiled model, a training checkpoint or a package file."""
    cls = calculator_class()
    path = str(model_path)
    if path.endswith(_SAVED_MODEL_SUFFIXES):
        loader = getattr(cls, "_from_saved_model", None)
        if loader is not None:
            return loader(path, device=device, **kwargs)
    for constructor in ("from_compiled_model", "from_deployed_model"):
        factory = getattr(cls, constructor, None)
        if factory is not None:
            return factory(path, device=device, **kwargs)
    raise RuntimeError(
        f"installed nequip {version()} offers no loader for {path}; update "
        "alphaqchip.atomistics.nequip_adapter for this version"
    )


def training_config(
    *,
    train: str | Path,
    val: str | Path,
    test: str | Path | None = None,
    species: Sequence[str],
    cutoff_angstrom: float = 4.0,
    max_epochs: int = 100,
    num_layers: int = 3,
    num_features: int = 32,
    l_max: int = 1,
    batch_size: int = 4,
    learning_rate: float = 0.01,
    seed: int = 1,
    zbl: bool = True,
    accelerator: str = "auto",
    model_dtype: str = "float32",
) -> dict[str, Any]:
    """Training config (NequIP 0.7+ Hydra format) for energies + forces from extXYZ files.

    Defaults are small; scale ``num_layers``/``num_features``/``max_epochs`` for
    production runs. ``zbl`` adds NequIP's ZBL pair term (metal units), which
    keeps close contacts repulsive where training data are sparse.
    """
    dataloader = {"_target_": "torch.utils.data.DataLoader", "batch_size": batch_size}
    model: dict[str, Any] = {
        "_target_": "nequip.model.NequIPGNNModel",
        "seed": "${seed}",
        "model_dtype": model_dtype,
        "type_names": "${model_type_names}",
        "r_max": "${cutoff_radius}",
        "l_max": l_max,
        "parity": True,
        "num_layers": num_layers,
        "num_features": num_features,
        "radial_mlp_depth": 1,
        "radial_mlp_width": 2 * num_features,
        "avg_num_neighbors": "${training_data_stats:num_neighbors_mean}",
        "per_type_energy_shifts": "${training_data_stats:per_atom_energy_mean}",
        "per_type_energy_scales": "${training_data_stats:forces_rms}",
    }
    if zbl:
        model["pair_potential"] = {
            "_target_": "nequip.nn.pair_potential.ZBL",
            "units": "metal",
            "chemical_species": "${chemical_species}",
        }
    metrics = {
        "_target_": "nequip.train.EnergyForceMetrics",
        "coeffs": {"total_energy_mae": 1.0, "forces_mae": 1.0},
    }
    data: dict[str, Any] = {
        "_target_": "nequip.data.datamodule.ASEDataModule",
        "seed": "${seed}",
        "train_file_path": str(Path(train).resolve()),
        "val_file_path": str(Path(val).resolve()),
        "transforms": [
            {
                "_target_": "nequip.data.transforms.ChemicalSpeciesToAtomTypeMapper",
                "model_type_names": "${model_type_names}",
                "chemical_species_to_atom_type_map": "${list_to_identity_dict:${chemical_species}}",
            },
            {
                "_target_": "nequip.data.transforms.NeighborListTransform",
                "r_max": "${cutoff_radius}",
            },
        ],
        "train_dataloader": {**dataloader, "shuffle": True},
        "val_dataloader": dataloader,
        "stats_manager": {
            "_target_": "nequip.data.CommonDataStatisticsManager",
            "type_names": "${model_type_names}",
        },
    }
    if test is not None:
        data["test_file_path"] = str(Path(test).resolve())
        data["test_dataloader"] = dataloader
    return {
        "run": ["train", "test"] if test is not None else ["train"],
        "seed": seed,
        "cutoff_radius": cutoff_angstrom,
        "chemical_species": list(species),
        "model_type_names": "${chemical_species}",
        "data": data,
        "trainer": {
            "_target_": "lightning.Trainer",
            "default_root_dir": "${hydra:runtime.output_dir}",  # logs next to checkpoints
            "max_epochs": max_epochs,
            "accelerator": accelerator,
            "check_val_every_n_epoch": 1,
            "log_every_n_steps": 5,
            "enable_progress_bar": False,
            "callbacks": [
                {
                    "_target_": "lightning.pytorch.callbacks.ModelCheckpoint",
                    "monitor": "val0_epoch/weighted_sum",
                    "dirpath": "${hydra:runtime.output_dir}",
                    "filename": "best",
                    "save_last": True,
                }
            ],
        },
        "training_module": {
            "_target_": "nequip.train.EMALightningModule",
            "loss": {
                "_target_": "nequip.train.EnergyForceLoss",
                "per_atom_energy": True,
                "coeffs": {"total_energy": 1.0, "forces": 1.0},
            },
            "val_metrics": metrics,
            "test_metrics": metrics,
            "optimizer": {"_target_": "torch.optim.Adam", "lr": learning_rate},
            "model": model,
        },
    }


def write_training_config(path: str | Path, **kwargs: Any) -> Path:
    """Write :func:`training_config` as YAML (keyword arguments as there)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(training_config(**kwargs), sort_keys=False))
    return path


def training_command(config: str | Path, overrides: Sequence[str] = ()) -> list[str]:
    """Command line to train from a config (0.7+: Hydra config dir/name; 0.6: YAML file)."""
    config = Path(config)
    if _version_tuple() < (0, 7):
        return ["nequip-train", str(config)]
    return ["nequip-train", "-cp", str(config.parent.resolve()), "-cn", config.stem, *overrides]
