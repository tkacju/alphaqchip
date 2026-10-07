"""Quantum-safe cryptography assessment: is an algorithm at risk, and by when?

For a chosen algorithm the service reports the quantum attack, the best published
resource estimate (with its hardware assumptions and citation), Mosca's risk test
(shelf life + migration time > time to a cryptographically relevant quantum computer)
and the NIST transition with its replacement.

The time to such a computer is the user's assumption: no consensus forecast exists. A
resource estimate is not an execution: running Shor's algorithm would need a
fault-tolerant QPU that does not exist, so that route is infeasible. No real key is
attacked.
"""

from __future__ import annotations

import time
from typing import Any

from alphaqchip.campaign.planner import Representation, Resource
from alphaqchip.engine.core import AVAILABLE, Evidence, Param, Route, UseCase

NIST_TRANSITION = (
    "NIST IR 8547 (initial public draft, November 2024) proposes deprecating quantum-vulnerable "
    "public-key algorithms after 2030 and disallowing them after 2035; check the final version"
)
FIPS = (
    "FIPS 203 (ML-KEM), FIPS 204 (ML-DSA), FIPS 205 (SLH-DSA), finalized by NIST on 13 August 2024"
)
MOSCA = (
    "Mosca, 'Cybersecurity in an era with quantum computers: will we be ready?', "
    "IACR ePrint 2015/1075"
)
REPLACE_PUBLIC_KEY = (
    "ML-KEM-768 (FIPS 203) for key establishment, ML-DSA-65 (FIPS 204) for signatures"
)

ALGORITHMS: dict[str, dict[str, Any]] = {
    "RSA-2048": {
        "family": "public key: integer factoring",
        "attack": "Shor's algorithm",
        "vulnerable": True,
        "estimate": "less than a week with fewer than one million noisy qubits",
        "assumptions": "0.1 % gate error, 1 µs surface-code cycle, 10 µs control reaction time, "
        "nearest-neighbour grid",
        "citation": "Gidney, arXiv:2505.15917 (2025); earlier estimate 20 million noisy "
        "qubits, 8 hours: Gidney & Ekerå, arXiv:1905.09749 (2019)",
        "replace": REPLACE_PUBLIC_KEY,
    },
    "RSA-3072": {
        "family": "public key: integer factoring",
        "attack": "Shor's algorithm",
        "vulnerable": True,
        "estimate": "more than for RSA-2048; Shor's algorithm stays polynomial in the key size",
        "assumptions": "no separate estimate is used here",
        "citation": "scaling argument; see the RSA-2048 estimates",
        "replace": REPLACE_PUBLIC_KEY,
    },
    "ECC P-256": {
        "family": "public key: elliptic-curve discrete logarithm",
        "attack": "Shor's algorithm",
        "vulnerable": True,
        "estimate": "about 50 million Toffoli gates per key",
        "assumptions": "active-volume architecture; with non-local connections one key every "
        "10 minutes on 6,000 modules of 1,152 physical qubits, one every 38 hours with "
        "strictly 2D-local connectivity",
        "citation": "Litinski, arXiv:2306.08585 (2023)",
        "replace": REPLACE_PUBLIC_KEY,
    },
    "AES-128": {
        "family": "symmetric cipher",
        "attack": "Grover's algorithm (quadratic speed-up, parallelises poorly)",
        "vulnerable": False,
        "estimate": "about 2^64 sequential Grover iterations in principle",
        "assumptions": "NIST defines post-quantum security category 1 as at least as hard "
        "as AES-128 key search",
        "citation": "NIST PQC call for proposals (2016), security categories",
        "replace": "AES-256 for secrets that must stay confidential for decades (margin)",
    },
    "AES-256": {
        "family": "symmetric cipher",
        "attack": "Grover's algorithm",
        "vulnerable": False,
        "estimate": "about 2^128 sequential Grover iterations in principle",
        "assumptions": "NIST security category 5 is defined by AES-256 key search",
        "citation": "NIST PQC call for proposals (2016), security categories",
        "replace": "none needed",
    },
    "ML-KEM-768": {
        "family": "post-quantum key encapsulation (module lattices)",
        "attack": "no known quantum attack better than classical ones",
        "vulnerable": False,
        "estimate": "designed for NIST security category 3",
        "assumptions": "standardised after an eight-year public evaluation",
        "citation": FIPS,
        "replace": "none needed; deploy in hybrid mode with a classical scheme during transition",
    },
    "ML-DSA-65": {
        "family": "post-quantum signature (module lattices)",
        "attack": "no known quantum attack better than classical ones",
        "vulnerable": False,
        "estimate": "designed for NIST security category 3",
        "assumptions": "standardised after an eight-year public evaluation",
        "citation": FIPS,
        "replace": "none needed",
    },
}


class CryptoAssessment(UseCase):
    id = "security.pqc"
    domain = "security"
    title = "Quantum-safe crypto assessment"
    summary = (
        "Is an algorithm at risk from quantum computers, and by when? Published resource "
        "estimates, Mosca's risk test and the NIST transition, with the replacement."
    )
    representation = Representation.SIMULATION
    quality_label = "sourced assessment"
    params = (
        Param("algorithm", "Algorithm", "choice", "RSA-2048", choices=tuple(ALGORITHMS)),
        Param(
            "shelf_life",
            "Data shelf life",
            "float",
            10,
            0,
            50,
            unit="years",
            help="how long the protected data must stay confidential",
        ),
        Param(
            "migration",
            "Migration time",
            "float",
            5,
            0,
            20,
            unit="years",
            help="how long moving to post-quantum algorithms will take",
        ),
        Param(
            "crqc",
            "Time to a cryptanalytic quantum computer",
            "float",
            15,
            1,
            50,
            unit="years",
            help="your assumption: no consensus forecast exists",
        ),
    )

    def profile(self, p: dict[str, Any], env: Any) -> dict[str, Any]:
        facts = ALGORITHMS[p["algorithm"]]
        return {
            "problem": f"quantum-attack resource estimate for {p['algorithm']}",
            "family": facts["family"],
            "attack": facts["attack"],
            "input": "algorithm choice and the user's time assumptions (no keys)",
        }

    def routes(self, p: dict[str, Any], env: Any) -> list[Route]:
        facts = ALGORITHMS[p["algorithm"]]
        routes = [
            Route(
                "cpu.assess",
                Resource.CPU,
                "sourced resource estimates + Mosca test",
                AVAILABLE,
                1e-3,
                None,
                Evidence.LITERATURE,
                "table of published estimates; arithmetic",
                facts["citation"],
            ),
            Route(
                "gpu.none",
                Resource.GPU,
                "nothing to accelerate",
                "not needed",
                note="a table lookup and arithmetic: no GPU work",
            ),
        ]
        attack = facts["attack"].split(" (")[0]
        routes.append(
            Route(
                "qpu.attack",
                Resource.TSGP_QPU,
                f"execute {attack}",
                "infeasible",
                note="needs a fault-tolerant QPU far beyond any existing machine; a resource "
                "estimate is not an execution, and attacking keys is not this service",
                citation=facts["citation"],
                acceptance="not applicable",
            )
        )
        routes.append(
            Route(
                "qpu.external",
                Resource.EXTERNAL_QPU,
                f"execute {attack}",
                "infeasible",
                note="no external QPU can run it at cryptographic size",
                acceptance="not applicable",
            )
        )
        return routes

    def run(self, route: Route, p: dict[str, Any], env: Any) -> dict[str, Any]:
        start = time.perf_counter()
        facts = ALGORITHMS[p["algorithm"]]
        exposure = p["shelf_life"] + p["migration"]
        margin = p["crqc"] - exposure
        if not facts["vulnerable"]:
            verdict = "not broken by known quantum attacks"
        elif margin < 0:
            verdict = "at risk: data protected today can be exposed before migration completes"
        elif margin < 1:
            verdict = "at the limit: any delay in migration exposes data protected today"
        else:
            verdict = "vulnerable, but within your time assumptions migration can finish first"
        return {
            "algorithm": p["algorithm"],
            "family": facts["family"],
            "quantum attack": facts["attack"],
            "quantum-vulnerable": facts["vulnerable"],
            "best published estimate": facts["estimate"],
            "assumptions": facts["assumptions"],
            "citation": facts["citation"],
            "Mosca test": f"shelf life {p['shelf_life']:g} y + migration {p['migration']:g} y = "
            f"{exposure:g} y vs assumed {p['crqc']:g} y to a cryptanalytic quantum computer",
            "margin (years)": margin,
            "verdict": verdict,
            "NIST transition": NIST_TRANSITION if facts["vulnerable"] else FIPS,
            "recommendation": facts["replace"],
            "risk model": MOSCA,
            "seconds": time.perf_counter() - start,
        }
