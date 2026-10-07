"""Use cases of the decision engine (one plugin each): processor, security, compute."""

from __future__ import annotations

from alphaqchip.engine.core import UseCase
from alphaqchip.engine.usecases.anomaly import AnomalyDetection
from alphaqchip.engine.usecases.keys import KeyMaterial
from alphaqchip.engine.usecases.linsolve import LinearSolve
from alphaqchip.engine.usecases.maxcut import MaxCut
from alphaqchip.engine.usecases.pqc import CryptoAssessment
from alphaqchip.engine.usecases.processor import ProcessorDiscovery

USECASES: dict[str, UseCase] = {
    u.id: u
    for u in (
        ProcessorDiscovery(),
        CryptoAssessment(),
        KeyMaterial(),
        AnomalyDetection(),
        MaxCut(),
        LinearSolve(),
    )
}
