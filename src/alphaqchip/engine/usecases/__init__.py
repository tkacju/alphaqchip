"""Single-kernel use cases of the decision engine: kernel benchmarks and the processor
campaign. Multi-kernel workloads (security services) live in ``alphaqchip.engine.packs``."""

from __future__ import annotations

from alphaqchip.engine.core import UseCase
from alphaqchip.engine.usecases.anomaly import AnomalyDetection
from alphaqchip.engine.usecases.linsolve import LinearSolve
from alphaqchip.engine.usecases.maxcut import MaxCut
from alphaqchip.engine.usecases.processor import ProcessorDiscovery

USECASES: dict[str, UseCase] = {
    u.id: u
    for u in (
        ProcessorDiscovery(),
        AnomalyDetection(),
        MaxCut(),
        LinearSolve(),
    )
}
