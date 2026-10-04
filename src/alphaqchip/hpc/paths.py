"""Filesystem locations from environment variables (never hard-coded).

``ALPHAQCHIP_DATA``     curated inputs and datasets (read-mostly)
``ALPHAQCHIP_SCRATCH``  large temporary files (node-local or parallel scratch)
``ALPHAQCHIP_RESULTS``  run records, Parquet tables, plots, checkpoints

The local profile falls back to ``./data``, ``./scratch`` and ``./results``
relative to the working directory; the HPC profile requires the variables.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

ENV_DATA = "ALPHAQCHIP_DATA"
ENV_SCRATCH = "ALPHAQCHIP_SCRATCH"
ENV_RESULTS = "ALPHAQCHIP_RESULTS"
REQUIRED_ON_HPC = (ENV_DATA, ENV_SCRATCH, ENV_RESULTS)


@dataclass(frozen=True)
class ProjectPaths:
    data: Path
    scratch: Path
    results: Path

    @classmethod
    def from_strings(cls, data: str, scratch: str, results: str) -> ProjectPaths:
        return cls(
            Path(data).expanduser().resolve(),
            Path(scratch).expanduser().resolve(),
            Path(results).expanduser().resolve(),
        )

    @classmethod
    def from_environment(cls, *, require: bool = False) -> ProjectPaths:
        missing = [v for v in REQUIRED_ON_HPC if v not in os.environ]
        if require and missing:
            raise OSError(f"missing environment variables: {', '.join(missing)}")
        return cls.from_strings(
            os.environ.get(ENV_DATA, "data"),
            os.environ.get(ENV_SCRATCH, "scratch"),
            os.environ.get(ENV_RESULTS, "results"),
        )
