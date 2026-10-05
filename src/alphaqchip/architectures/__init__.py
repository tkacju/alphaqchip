"""Architecture families. Importing this package registers all builders."""

from alphaqchip.architectures import (  # noqa: F401  (imports register builders)
    diamond,
    fullerene,
    heterogeneous,
    hybrid,
    molecular_spin,
    photonic,
    reference,
    sic,
)
from alphaqchip.architectures.base import (
    BUILDERS,
    ArchitectureConfig,
    Override,
    apply_overrides,
    build_candidate,
    validate_params,
)

__all__ = [
    "BUILDERS",
    "ArchitectureConfig",
    "Override",
    "apply_overrides",
    "build_candidate",
    "validate_params",
]
