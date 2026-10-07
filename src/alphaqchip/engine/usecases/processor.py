"""Processor design: the room-temperature qubit discovery campaign as an engine request.

A campaign is a multi-stage workload (docs/discovery.md): the screen and the local
resolvers run on the CPU, DFT is a cluster job, layout training a GPU job, and gaps no
computation closes are data needs. The engine shows that routing; running it opens the
campaign intake, where the campaign planner routes every finalist's gaps.
"""

from __future__ import annotations

from typing import Any

from alphaqchip.campaign.planner import RESOLVERS, Representation, Resource
from alphaqchip.engine.core import AVAILABLE, Environment, Evidence, Param, Route, UseCase

STAGE_STATUS = {
    "circuit_qec": AVAILABLE,
    "cce_bath": AVAILABLE,
    "layout": AVAILABLE,
    "dft_hyperfine": "needs HPC",
    "qpu_chemistry": "no backend",
    "measurement": "needs data",
}
STAGE_NOTE = {
    "needs HPC": "a cluster job (experiment=dft_hyperfine_nc60), listed by the campaign",
    "no backend": "QPU slot: shown wherever it could close a gap, no backend yet",
    "needs data": "a measurement or a literature value closes it",
}
CAMPAIGN_SECONDS = {"smoke": 20.0, "real_data": 60.0, "room_temperature": 170.0}  # measured


class ProcessorDiscovery(UseCase):
    id = "processor.discovery"
    domain = "processor"
    title = "Room-temperature qubit processor design"
    summary = (
        "Screen thousands of qubit architectures, select finalists from Pareto fronts and "
        "escalate each to the computation its evidence lacks (AlphaQChip campaign)."
    )
    representation = Representation.SIMULATION
    quality_label = "dossier evidence and circuit-level threshold distance"
    params = (
        Param(
            "preset",
            "Campaign",
            "choice",
            "real_data",
            choices=("smoke", "room_temperature", "real_data"),
            help="real_data: NV- and 15N@C60 only; room_temperature: all platforms",
        ),
    )

    def profile(self, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        return {
            "problem": "multi-objective architecture search with escalation by need",
            "campaign": p["preset"],
            "stages": "screen -> Pareto selection -> dossiers -> resolvers by gap",
        }

    def routes(self, p: dict[str, Any], env: Environment) -> list[Route]:
        routes = [
            Route(
                "cpu.campaign",
                Resource.CPU,
                "discovery campaign (screen + local resolvers)",
                AVAILABLE,
                CAMPAIGN_SECONDS[p["preset"]],
                None,
                Evidence.MEASURED,
                "measured on this laptop 2026-10-07: smoke ~20 s, real_data ~55 s, "
                "room_temperature ~170 s",
            ),
        ]
        for r in RESOLVERS:
            status = STAGE_STATUS.get(r.name, AVAILABLE)
            if status == AVAILABLE:
                status, note = "within the campaign", f"runs inside the campaign ({r.cost})"
            else:
                note = STAGE_NOTE[status]
            routes.append(
                Route(
                    f"stage.{r.name}",
                    r.resource,
                    r.title,
                    status,
                    note=note,
                    acceptance="not run: no backend"
                    if r.resource in (Resource.TSGP_QPU, Resource.EXTERNAL_QPU)
                    else "",
                )
            )
        return routes

    def run(self, route: Route, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        return {"campaign": p["preset"], "open": f"#/new?preset={p['preset']}"}
