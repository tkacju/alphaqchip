"""Stim circuit construction (optional dependency: ``pip install -e ".[qec]"``)."""

from __future__ import annotations

from typing import Any, Literal

from alphaqchip.qec.noise_model import CircuitNoiseModel


def is_available() -> bool:
    try:
        import stim  # noqa: F401
    except ImportError:
        return False
    return True


def build_memory_circuit(
    noise: CircuitNoiseModel,
    distance: int,
    rounds: int | None = None,
    basis: Literal["x", "z"] = "z",
) -> Any:
    """Rotated surface-code memory experiment with circuit noise from ``noise``.

    See :meth:`CircuitNoiseModel.stim_parameters` for the mapping limitations.
    """
    try:
        import stim
    except ImportError as exc:
        raise ImportError('Stim is optional: pip install -e ".[qec]"') from exc
    return stim.Circuit.generated(
        f"surface_code:rotated_memory_{basis}",
        distance=distance,
        rounds=rounds or distance,
        **noise.stim_parameters(),
    )
