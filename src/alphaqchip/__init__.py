"""AlphaQChip: search for the lowest-cost physical architecture that could support
a fault-tolerant logical qubit at 300 K.

This package is research infrastructure. Built-in physics evaluators are toy
(fidelity F0) models; every value they produce carries provenance flags that
mark it as toy. See ``docs/physics_contracts.md``.
"""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("alphaqchip")
except PackageNotFoundError:  # running from a source checkout without install
    __version__ = "0.0.0+unknown"

TOY_BANNER = "TOY / NOT EXPERIMENTAL DATA"

__all__ = ["TOY_BANNER", "__version__"]
