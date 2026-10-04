"""NequIP adapter (optional: ``pip install -e ".[nequip]"`` on the GPU cluster).

NequIP's Python API and config format changed between releases (0.6.x used a
flat YAML and ``nequip-deploy``; 0.7+ uses a Hydra/Lightning workflow with
compiled models). This adapter therefore:

* detects the installed version,
* loads a trained model as an ASE calculator using whichever constructor the
  installed version provides,
* builds training commands from a config path chosen per version.

Verify method names against the installed version's documentation; the
adapter fails loudly rather than guessing.
"""

from __future__ import annotations

from importlib import metadata
from pathlib import Path
from typing import Any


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


def load_calculator(model_path: str | Path, *, device: str = "cpu", **kwargs: Any) -> Any:
    """ASE calculator for a trained/deployed NequIP model."""
    if not is_available():
        raise ImportError('NequIP is not installed: pip install -e ".[nequip]" (GPU cluster)')
    from nequip.ase import NequIPCalculator

    path = str(model_path)
    for constructor in ("from_compiled_model", "from_deployed_model"):
        factory = getattr(NequIPCalculator, constructor, None)
        if factory is not None:
            return factory(path, device=device, **kwargs)
    raise RuntimeError(
        f"installed nequip {version()} exposes neither from_compiled_model nor "
        "from_deployed_model; update alphaqchip.atomistics.nequip_adapter for this version"
    )


def training_command(config: str | Path) -> list[str]:
    """Command line to train from a config (0.7+: Hydra config dir/name; 0.6: YAML file)."""
    config = Path(config)
    v = version() or "0.7"
    major_minor = tuple(int(x) for x in v.split(".")[:2] if x.isdigit())
    if major_minor and major_minor < (0, 7):
        return ["nequip-train", str(config)]
    return ["nequip-train", "-cp", str(config.parent.resolve()), "-cn", config.stem]
