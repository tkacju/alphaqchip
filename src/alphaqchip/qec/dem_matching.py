"""Matching decoders from a Stim detector error model, with a correct merge of parallel edges.

**The artefact this fixes (Experimental Gate 0, WS1).**
``pymatching.Matching.from_detector_error_model`` (pymatching 2.x) adds every graphlike
component of every DEM error as an edge. It merges edges that join the same detectors
("parallel edges"): their probabilities combine as independent, but the merged edge keeps the
observable label of the *first* edge in DEM order. When parallel mechanisms flip different
observables, a common mechanism can end up with a rare mechanism's label.

This happens with the correlated ZZ channel at d = 3. A ZZ pair times a single Z on the third
qubit of a logical string is a logical operator, so the two have the same symptom and opposite
labels. Stim lists ``error(0.0001) D0`` (ZZ) before ``error(0.012) D0 L0`` (single Z), and the
merged edge mis-corrects the most common data error. That inflated the Phase II-III d = 3
logical error and the reported Lambda 3->5 ~ 5 (traced in Phase IV,
``docs/phase4/data/independent_qec.json``).

**The fix (``mode="ml"``, the default).** For each symptom (one or two detectors):
- the edge fires with the exact probability that an odd number of its mechanisms fire;
- it carries the observable mask that is most likely given that it fires, computed exactly
  over the mechanisms by a small dynamic program.

Like pymatching, this drops components with more than two detectors or with none; the counts
are reported.

**Legacy mode.** ``ALPHAQCHIP_DECODER=legacy`` in the environment (or ``mode="legacy"``)
restores pymatching's own construction, so historical outputs can be reproduced.
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Any

import numpy as np

ENV_VAR = "ALPHAQCHIP_DECODER"
MODES = ("ml", "legacy")


def decoder_mode(mode: str | None = None) -> str:
    """The decoder construction in force: ``mode`` if given, else ``$ALPHAQCHIP_DECODER``,
    else ``"ml"``."""
    m = (mode if mode is not None else os.environ.get(ENV_VAR, "ml")).strip().lower()
    if m not in MODES:
        raise ValueError(f"decoder mode {m!r} is not one of {MODES} (set by {ENV_VAR})")
    return m


@contextmanager
def forced_mode(mode: str) -> Iterator[None]:
    """Set ``$ALPHAQCHIP_DECODER`` for the duration (to rerun a historical pipeline in both
    modes in one process). Not thread-safe; worker processes started inside inherit it."""
    decoder_mode(mode)
    old = os.environ.get(ENV_VAR)
    os.environ[ENV_VAR] = mode
    try:
        yield
    finally:
        if old is None:
            os.environ.pop(ENV_VAR, None)
        else:
            os.environ[ENV_VAR] = old


@dataclass(frozen=True)
class MergedEdge:
    detectors: tuple[int, ...]  # one detector (a boundary edge) or two
    p: float  # probability that the edge fires: an odd number of its mechanisms fire
    observables: int  # bit mask of the most likely observable flips given that it fires
    p_minority: float  # P(another observable mask | the edge fires)
    n_mechanisms: int


@dataclass(frozen=True)
class MergedGraph:
    num_detectors: int
    num_observables: int
    edges: tuple[MergedEdge, ...]
    dropped_hyperedges: int  # components with more than two detectors
    dropped_undetectable: int  # components with no detectors (observable flips only)


def graphlike_components(dem: Any) -> Iterator[tuple[float, tuple[int, ...], int]]:
    """(p, sorted detectors, observable mask) of every component of every error in the
    flattened DEM. A decomposed error (``^``) yields one component per part, each with the
    error's full probability, as pymatching does."""
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = float(inst.args_copy()[0])
        dets: list[int] = []
        obs = 0
        for t in inst.targets_copy():
            if t.is_separator():
                yield p, tuple(sorted(dets)), obs
                dets, obs = [], 0
            elif t.is_relative_detector_id():
                dets.append(int(t.val))
            elif t.is_logical_observable_id():
                obs ^= 1 << int(t.val)
        yield p, tuple(sorted(dets)), obs


def _odd_parity_by_mask(mechanisms: list[tuple[float, int]]) -> dict[int, float]:
    """P(odd number fire, net observable mask) for independent mechanisms (p, mask)."""
    dist: dict[tuple[int, int], float] = {(0, 0): 1.0}
    for p, mask in mechanisms:
        new: dict[tuple[int, int], float] = {}
        for (par, mk), q in dist.items():
            new[(par, mk)] = new.get((par, mk), 0.0) + q * (1.0 - p)
            key = (1 - par, mk ^ mask)
            new[key] = new.get(key, 0.0) + q * p
        dist = new
    return {mk: q for (par, mk), q in dist.items() if par == 1}


def merge_dem(dem: Any) -> MergedGraph:
    """The matching graph with maximum-likelihood labels (edges in order of first appearance,
    as pymatching inserts them)."""
    groups: dict[tuple[int, ...], list[tuple[float, int]]] = {}
    hyper = undetectable = 0
    for p, dets, obs in graphlike_components(dem):
        if p <= 0.0:
            continue
        if len(dets) == 0:
            undetectable += 1
            continue
        if len(dets) > 2:
            hyper += 1
            continue
        groups.setdefault(dets, []).append((p, obs))
    edges = []
    for dets, mech in groups.items():
        odd = _odd_parity_by_mask(mech)
        p_fire = sum(odd.values())
        if p_fire <= 0.0:
            continue
        label = max(sorted(odd), key=lambda mk: odd[mk])  # ties: the smaller mask
        edges.append(MergedEdge(dets, p_fire, label, 1.0 - odd[label] / p_fire, len(mech)))
    return MergedGraph(int(dem.num_detectors), int(dem.num_observables), tuple(edges), hyper,
                       undetectable)


def label_conflicts(dem: Any) -> list[dict[str, Any]]:
    """Symptoms whose parallel mechanisms flip different observables: where the merge rule
    decides the decoder. For each: the mechanisms, the label pymatching's merge keeps (the
    first) and the maximum-likelihood label."""
    groups: dict[tuple[int, ...], list[tuple[float, int]]] = {}
    for p, dets, obs in graphlike_components(dem):
        if p > 0.0 and 1 <= len(dets) <= 2:
            groups.setdefault(dets, []).append((p, obs))
    out = []
    for dets, mech in groups.items():
        if len({mk for _, mk in mech}) < 2:
            continue
        odd = _odd_parity_by_mask(mech)
        p_fire = sum(odd.values())
        ml = max(sorted(odd), key=lambda mk: odd[mk])
        out.append({"detectors": list(dets), "mechanisms": [[p, mk] for p, mk in mech],
                    "p_edge": p_fire, "legacy_label": mech[0][1], "ml_label": ml,
                    "p_label_given_fire": {str(mk): q / p_fire for mk, q in sorted(odd.items())},
                    "labels_differ": mech[0][1] != ml})
    return out


def _weights(p: np.ndarray) -> np.ndarray:
    pp = np.clip(p, 1e-300, 1.0 - 1e-16)
    return np.asarray(np.log((1.0 - pp) / pp))


def matching_from_graph(graph: MergedGraph) -> Any:
    import pymatching
    import scipy.sparse as sp

    rows: list[int] = []
    cols: list[int] = []
    fr: list[int] = []
    fc: list[int] = []
    for j, e in enumerate(graph.edges):
        for k in e.detectors:
            rows.append(k)
            cols.append(j)
        for o in range(graph.num_observables):
            if e.observables >> o & 1:
                fr.append(o)
                fc.append(j)
    n = len(graph.edges)
    h = sp.csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)),
                      shape=(graph.num_detectors, n))
    f = sp.csc_matrix((np.ones(len(fr), dtype=np.uint8), (fr, fc)),
                      shape=(max(1, graph.num_observables), n))
    p = np.array([e.p for e in graph.edges], dtype=float)
    return pymatching.Matching(h, weights=_weights(p), error_probabilities=p, faults_matrix=f,
                               use_virtual_boundary_node=True)


def matching_from_dem(dem: Any, mode: str | None = None) -> Any:
    """A pymatching decoder for a Stim DEM: the maximum-likelihood merge by default, or
    pymatching's own construction with ``mode="legacy"`` / ``ALPHAQCHIP_DECODER=legacy``."""
    if decoder_mode(mode) == "legacy":
        import pymatching

        return pymatching.Matching.from_detector_error_model(dem)
    return matching_from_graph(merge_dem(dem))


def matching_from_circuit(circuit: Any, mode: str | None = None, **dem_kwargs: Any) -> Any:
    """``matching_from_dem(circuit.detector_error_model(decompose_errors=True, ...))``."""
    kw = {"decompose_errors": True, **dem_kwargs}
    return matching_from_dem(circuit.detector_error_model(**kw), mode)
