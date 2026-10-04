"""MACE adapter (optional: ``pip install -e ".[mace]"``).

The parent project already used MACE-MP-0 for C60 MD (see the project learning
2026-05-23 "MACE-MP-0 MD phonon pipeline"). Foundation models are convenient
for structure generation and pre-screening but must not be used as labels for
the implantation potential without DFT validation at short range.
"""

from __future__ import annotations

from importlib import metadata
from pathlib import Path
from typing import Any


def is_available() -> bool:
    try:
        import mace  # noqa: F401
    except ImportError:
        return False
    return True


def version() -> str | None:
    try:
        return metadata.version("mace-torch")
    except metadata.PackageNotFoundError:
        return None


def load_calculator(
    model_paths: str | Path | list[str | Path], *, device: str = "cpu", **kwargs: Any
) -> Any:
    if not is_available():
        raise ImportError('MACE is not installed: pip install -e ".[mace]"')
    from mace.calculators import MACECalculator

    paths = [str(p) for p in model_paths] if isinstance(model_paths, list) else str(model_paths)
    return MACECalculator(model_paths=paths, device=device, **kwargs)


def foundation_calculator(model: str = "small", *, device: str = "cpu", **kwargs: Any) -> Any:
    """MACE-MP foundation model (downloads weights on first use; check the licence)."""
    if not is_available():
        raise ImportError('MACE is not installed: pip install -e ".[mace]"')
    from mace.calculators import mace_mp

    return mace_mp(model=model, device=device, **kwargs)
