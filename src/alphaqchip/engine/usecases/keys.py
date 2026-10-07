"""Key material: where entropy may come from, and health tests on what was drawn.

Routes:
* the operating system's CSPRNG (``os.urandom``) on the CPU;
* a quantum random number generator on the TSGP QPU (no backend) or an external one
  (no connector);
* an emulated QPU: refused. A classical simulation of quantum measurements draws from a
  pseudo-random generator, so it adds no entropy and must never produce keys.

When the request requires quantum entropy and no quantum source exists, the engine
refuses the request instead of substituting a classical source.

The key bytes never leave the run: the record holds a SHA-256 fingerprint and the
statistics of NIST SP 800-22 tests (frequency, block frequency, runs). Statistical tests
detect gross failures; they cannot certify entropy.
"""

from __future__ import annotations

import hashlib
import math
import os
import time
from typing import Any

import numpy as np
from scipy.special import erfc, gammaincc

from alphaqchip.campaign.planner import Representation, Resource
from alphaqchip.engine.core import AVAILABLE, Evidence, Param, Route, UseCase

ALPHA = 0.01  # SP 800-22 significance level
SP800_22 = "NIST SP 800-22 Rev. 1a, sections 2.1-2.3"


def frequency_test(bits: np.ndarray) -> float:
    """Monobit frequency test p-value (SP 800-22, 2.1)."""
    s = np.abs(np.sum(2 * bits.astype(np.int64) - 1)) / math.sqrt(bits.size)
    return float(erfc(s / math.sqrt(2)))


def block_frequency_test(bits: np.ndarray, block: int = 128) -> float:
    """Frequency test within blocks (SP 800-22, 2.2)."""
    blocks = bits.size // block
    if blocks == 0:
        return float("nan")
    proportions = bits[: blocks * block].reshape(blocks, block).mean(axis=1)
    chi2 = 4.0 * block * float(np.sum((proportions - 0.5) ** 2))
    return float(gammaincc(blocks / 2.0, chi2 / 2.0))


def runs_test(bits: np.ndarray) -> float:
    """Runs test (SP 800-22, 2.3); 0 when the frequency prerequisite fails."""
    n = bits.size
    pi = bits.mean()
    if abs(pi - 0.5) >= 2.0 / math.sqrt(n):
        return 0.0
    runs = 1 + int(np.count_nonzero(bits[1:] != bits[:-1]))
    num = abs(runs - 2.0 * n * pi * (1 - pi))
    den = 2.0 * math.sqrt(2.0 * n) * pi * (1 - pi)
    return float(erfc(num / den))


class KeyMaterial(UseCase):
    id = "security.keys"
    domain = "security"
    title = "Key material: entropy source"
    summary = (
        "Draw key material from an approved entropy source and test it. Quantum randomness "
        "needs a quantum source: an emulated QPU is refused."
    )
    representation = Representation.DATA
    quality_label = "health tests passed (SP 800-22)"
    params = (
        Param("bytes", "Bytes", "int", 4096, 16, 1_048_576, help="amount of key material"),
        Param(
            "quantum_required",
            "Require quantum entropy",
            "bool",
            False,
            help="refuse rather than fall back to a classical source",
        ),
    )

    def profile(self, p: dict[str, Any], env: Any) -> dict[str, Any]:
        return {
            "problem": "entropy acquisition for keys",
            "bits": p["bytes"] * 8,
            "requirement": "quantum entropy" if p["quantum_required"] else "approved CSPRNG",
            "output": "fingerprint and test statistics only; the bytes are never stored",
        }

    def routes(self, p: dict[str, Any], env: Any) -> list[Route]:
        quantum_only = "the request requires quantum entropy" if p["quantum_required"] else ""
        seconds = p["bytes"] * 2e-9 + 1e-4
        return [
            Route(
                "cpu.csprng",
                Resource.CPU,
                "operating-system CSPRNG (os.urandom)",
                AVAILABLE,
                seconds,
                None,
                Evidence.MODEL,
                "kernel random generator; tests run on the CPU",
                blocked=quantum_only,
            ),
            Route(
                "gpu.none",
                Resource.GPU,
                "no entropy source",
                "not applicable",
                note="GPUs offer no entropy source",
            ),
            Route(
                "qpu.qrng",
                Resource.TSGP_QPU,
                "quantum random number generation",
                "no backend",
                note="no TSGP QPU or QRNG device is connected",
                acceptance="not run: no backend",
            ),
            Route(
                "qpu.external",
                Resource.EXTERNAL_QPU,
                "quantum random number generation",
                "no backend",
                note="no external QRNG or QPU connector is configured",
                acceptance="not run: no backend",
            ),
            Route(
                "qpu.emulator",
                Resource.CPU,
                "emulated QPU measurements",
                "refused",
                note="a classical simulation of quantum measurements uses a pseudo-random "
                "generator: it adds no entropy and must never produce keys",
                emulates=Resource.TSGP_QPU,
            ),
        ]

    def run(self, route: Route, p: dict[str, Any], env: Any) -> dict[str, Any]:
        if route.id != "cpu.csprng":
            raise ValueError(f"route {route.id} does not run here")
        start = time.perf_counter()
        data = os.urandom(p["bytes"])
        fingerprint = hashlib.sha256(data).hexdigest()
        bits = np.unpackbits(np.frombuffer(data, dtype=np.uint8))
        del data  # the key material is not kept
        tests = {
            "frequency": frequency_test(bits),
            "block frequency (M = 128)": block_frequency_test(bits),
            "runs": runs_test(bits),
        }
        seconds = time.perf_counter() - start
        return {
            "source": "os.urandom (operating-system CSPRNG)",
            "bits": int(bits.size),
            "sha256 fingerprint": fingerprint,
            "tests (p-values)": tests,
            "passed": int(sum(v >= ALPHA for v in tests.values())),
            "of": len(tests),
            "significance": ALPHA,
            "note": "statistical tests detect gross failures; they cannot certify entropy",
            "reference": SP800_22,
            "seconds": seconds,
        }
