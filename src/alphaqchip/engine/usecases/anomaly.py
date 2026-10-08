"""Anomaly detection on network-flow telemetry: a classical AI service on the CPU or GPU.

The telemetry is synthetic (TOY): normal flows lie near one low-dimensional subspace of
the feature space, anomalous flows near another. An autoencoder trained without labels
flags the flows it cannot reconstruct; the injected labels are used only to score the
result (ROC AUC, precision at the anomaly count).

Routes: PyTorch on the CPU or the GPU (time estimates from a timed epoch on each), and
quantum machine learning on a QPU (no backend; no demonstrated advantage over this
classical baseline on a matched budget).
"""

from __future__ import annotations

import math
import time
from functools import lru_cache
from typing import Any

import numpy as np

from alphaqchip.campaign.planner import Representation, Resource
from alphaqchip.engine.core import (
    AVAILABLE,
    Environment,
    Evidence,
    Param,
    Route,
    UseCase,
    measured,
)

LATENT = 4
BATCH = 1024
# Stated model for this generator: ROC AUC against the learning budget (optimiser steps x
# model width), measured 2026-10-07 on 16 features (rounded down):
#   ~1,500 -> 0.77-0.81, ~3,000 -> 0.89-0.90, >= 6,000 -> 0.99-1.00
AUC_BY_BUDGET = ((6000, 0.95), (2500, 0.85), (0, 0.75))


def training_steps(p: dict[str, Any]) -> int:
    return int(p["epochs"] * math.ceil(0.8 * p["flows"] / BATCH))


def expected_auc(p: dict[str, Any]) -> float:
    budget = training_steps(p) * p["width"]
    return next(auc for floor, auc in AUC_BY_BUDGET if budget >= floor)


@lru_cache(maxsize=8)
def _bench_flows(flows: int, features: int) -> np.ndarray:
    """The flows an epoch estimate is timed on."""
    return telemetry(flows, features, 0.01, 0)[0]


def telemetry(flows: int, features: int, rate: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Standardised synthetic flows and their labels (1 = injected anomaly)."""
    rng = np.random.default_rng(seed)
    normal = rng.standard_normal((LATENT, features))
    odd = rng.standard_normal((LATENT, features))
    x = rng.standard_normal((flows, LATENT)) @ normal
    labels = np.zeros(flows, dtype=np.int8)
    count = max(1, round(rate * flows))
    idx = rng.choice(flows, count, replace=False)
    x[idx] = rng.standard_normal((count, LATENT)) @ odd
    labels[idx] = 1
    x += 0.1 * rng.standard_normal(x.shape)
    x = (x - x.mean(axis=0)) / x.std(axis=0)
    return x.astype(np.float32), labels


def roc_auc(scores: np.ndarray, labels: np.ndarray) -> float:
    from scipy.stats import rankdata

    pos = labels == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(scores)
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def _model(features: int, width: int) -> Any:
    import torch

    return torch.nn.Sequential(
        torch.nn.Linear(features, width),
        torch.nn.ReLU(),
        torch.nn.Linear(width, LATENT),
        torch.nn.Linear(LATENT, width),
        torch.nn.ReLU(),
        torch.nn.Linear(width, features),
    )


def train(x: np.ndarray, epochs: int, width: int, device: str, seed: int) -> tuple[Any, float]:
    """Train the autoencoder; returns the model and the final epoch's mean loss."""
    import torch

    torch.manual_seed(seed)
    model = _model(x.shape[1], width).to(device)
    optimiser = torch.optim.Adam(model.parameters(), lr=1e-3)
    data = torch.from_numpy(x).to(device)
    gen = torch.Generator(device="cpu").manual_seed(seed)
    loss_value = float("nan")
    for _ in range(epochs):
        order = torch.randperm(data.shape[0], generator=gen).to(device)
        total = torch.zeros((), device=device)
        for start in range(0, data.shape[0], BATCH):
            batch = data[order[start : start + BATCH]]
            loss = torch.mean((model(batch) - batch) ** 2)
            optimiser.zero_grad()
            loss.backward()
            optimiser.step()
            total = total + loss.detach() * batch.shape[0]
        loss_value = float(total) / data.shape[0]  # one host sync per epoch
    return model, loss_value


def scores(model: Any, x: np.ndarray, device: str) -> np.ndarray:
    import torch

    with torch.no_grad():
        data = torch.from_numpy(x).to(device)
        errors = torch.mean((model(data) - data) ** 2, dim=1)
        return errors.cpu().numpy()


class AnomalyDetection(UseCase):
    id = "compute.anomaly"
    domain = "compute"
    title = "Autoencoder anomaly scoring (kernel)"
    summary = (
        "Flag unusual network flows with an unsupervised autoencoder: classical AI, routed "
        "to the CPU or the GPU by measured speed."
    )
    representation = Representation.GRAPH_AI
    quality_label = "ROC AUC on injected anomalies"
    synthetic_data = True
    params = (
        Param("flows", "Flows", "int", 50_000, 2_000, 200_000),
        Param("features", "Features per flow", "int", 16, 8, 64),
        Param("rate", "Anomaly rate", "float", 0.01, 0.001, 0.05),
        Param("width", "Model width", "int", 256, 16, 1024, help="hidden units"),
        Param("epochs", "Epochs", "int", 5, 1, 20),
        Param("seed", "Seed", "int", 11, 0, 1_000_000),
        Param("target", "Quality target", "float", 0.9, 0.5, 1.0, help="ROC AUC"),
    )

    def quality_target(self, p: dict[str, Any]) -> float | None:
        return float(p["target"])

    def profile(self, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        return {
            "problem": "unsupervised anomaly detection",
            "flows": p["flows"],
            "features": p["features"],
            "training flows": int(0.8 * p["flows"]),
            "input": "synthetic telemetry with injected anomalies (TOY)",
        }

    def _epoch_seconds(self, p: dict[str, Any], device: str) -> float:
        """Time of one epoch over all training flows, from a timed epoch over 8,192."""
        sample = 8192
        x = _bench_flows(sample, p["features"])
        key = f"anomaly.{device}.f{p['features']}.w{p['width']}"
        seconds = measured(
            key,
            lambda: train(x, 1, p["width"], device, 0),
            repeats=2,
            warmup=lambda: train(x[:BATCH], 1, p["width"], device, 0),
        )
        return seconds * (0.8 * p["flows"]) / sample

    def routes(self, p: dict[str, Any], env: Environment) -> list[Route]:
        steps = training_steps(p)
        note = (
            "one epoch timed on 8,192 flows, scaled linearly; quality: stated model from "
            f"measured runs ({steps} optimiser steps x width {p['width']} = learning budget "
            f"{steps * p['width']:,})"
        )
        cpu = self._epoch_seconds(p, "cpu") * p["epochs"]
        routes = [
            Route(
                "cpu.torch",
                Resource.CPU,
                f"autoencoder, width {p['width']} (PyTorch)",
                AVAILABLE,
                cpu,
                expected_auc(p),
                Evidence.MEASURED,
                note,
            ),
        ]
        if env.gpu:
            gpu = self._epoch_seconds(p, env.gpu) * p["epochs"]
            routes.append(
                Route(
                    "gpu.torch",
                    Resource.GPU,
                    f"autoencoder, width {p['width']} (PyTorch, {env.gpu})",
                    AVAILABLE,
                    gpu,
                    expected_auc(p),
                    Evidence.MEASURED,
                    note,
                )
            )
        else:
            routes.append(
                Route(
                    "gpu.torch",
                    Resource.GPU,
                    "autoencoder (PyTorch)",
                    "unavailable here",
                    note="no CUDA or Metal GPU found",
                )
            )
        routes += [
            Route(
                "hpc.none",
                Resource.HPC,
                "distributed training",
                "not needed",
                note="fits in memory here; a cluster pays off for streams beyond ~10^7 flows",
            ),
            Route(
                "qpu.qml",
                Resource.TSGP_QPU,
                "quantum machine learning",
                "no backend",
                note="no TSGP QPU backend; no demonstrated advantage over this baseline",
                acceptance="not run: no backend",
            ),
            Route(
                "qpu.external",
                Resource.EXTERNAL_QPU,
                "quantum machine learning",
                "no backend",
                note="no external QPU connector is configured",
                acceptance="not run: no backend",
            ),
        ]
        return routes

    def run(self, route: Route, p: dict[str, Any], env: Environment) -> dict[str, Any]:
        if route.id == "cpu.torch":
            device = "cpu"
        elif route.id == "gpu.torch" and env.gpu:
            device = env.gpu
        else:
            raise ValueError(f"route {route.id} does not run here")
        x, labels = telemetry(p["flows"], p["features"], p["rate"], p["seed"])
        split = int(0.8 * len(x))
        if device != "cpu":  # kernels compile per shape: warm up, untimed
            train(x[:BATCH], 1, p["width"], device, p["seed"])
        start = time.perf_counter()
        model, loss = train(x[:split], p["epochs"], p["width"], device, p["seed"])
        train_seconds = time.perf_counter() - start
        test_scores = scores(model, x[split:], device)
        test_labels = labels[split:]
        k = int(test_labels.sum())
        top = np.argsort(-test_scores)[:k] if k else np.array([], dtype=int)
        precision = float(test_labels[top].mean()) if k else float("nan")
        return {
            "device": device,
            "training flows": split,
            "test flows": int(len(x) - split),
            "anomalies in test": k,
            "ROC AUC": roc_auc(test_scores, test_labels),
            "precision at k": precision,
            "final loss": loss,
            "seconds": train_seconds,
            "seconds with scoring": time.perf_counter() - start,
            "input": "synthetic telemetry (TOY)",
        }
