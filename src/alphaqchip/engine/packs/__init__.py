"""Workload packs of TSGP Fabric (strategy section 7): adapters and templates over one
platform, not separate products."""

from __future__ import annotations

from typing import Any

from alphaqchip.engine.fabric import Workload
from alphaqchip.engine.packs.cyber import ThreatDetection

WORKLOADS: dict[str, Workload] = {w.id: w for w in (ThreatDetection(),)}

PACKS: list[dict[str, Any]] = [
    {
        "id": "cyber",
        "title": "Cyber / intelligence",
        "role": "security services",
        "inputs": "events, logs, graphs, documents, threat feeds",
        "classical": "ingest, entity resolution, embeddings, graph analytics, correlation",
        "quantum": "optimisation and graph subproblems, after benchmarking",
        "status": "active",
        "workloads": ["cyber.threat_detection"],
    },
    {
        "id": "materials",
        "title": "Chemistry / materials",
        "role": "the first-principles hardware branch",
        "inputs": "molecules, crystal structures, DFT outputs, experimental data",
        "classical": "ML, DFT, MD, numerical simulation",
        "quantum": "electronic structure / Hamiltonian simulation candidates",
        "status": "active",
        "workloads": [],
        "link": "#/new?preset=real_data",
        "link_title": "Room-temperature qubit design (AlphaQChip campaign)",
    },
    {
        "id": "sensors",
        "title": "Sensors / physics",
        "role": "sensor fusion and experiment telemetry",
        "inputs": "time series, RF/optical signals, experiment telemetry",
        "classical": "filtering, sensor fusion, PDE/numerical models, ML",
        "quantum": "optimisation / simulation candidates where a real resource case exists",
        "status": "planned",
        "workloads": [],
    },
]
