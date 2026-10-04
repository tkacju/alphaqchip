"""Atomic JSON checkpoints (safe against pre-emption on SLURM)."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import numpy as np

CHECKPOINT_NAME = "checkpoint.json"


def save_checkpoint(path: str | Path, state: dict[str, Any]) -> Path:
    """Write ``state`` atomically: temp file in the same directory, then ``os.replace``."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(state))
    os.replace(tmp, path)
    return path


def load_checkpoint(path: str | Path) -> dict[str, Any]:
    data = json.loads(Path(path).read_text())
    if not isinstance(data, dict):
        raise ValueError("checkpoint must contain a JSON object")
    return data


def rng_state(rng: np.random.Generator) -> dict[str, Any]:
    state = rng.bit_generator.state
    return {"bit_generator": state["bit_generator"], "state": state}


def rng_from_state(saved: dict[str, Any]) -> np.random.Generator:
    name = saved["bit_generator"]
    bit_generator = getattr(np.random, name)()
    bit_generator.state = saved["state"]
    return np.random.Generator(bit_generator)
