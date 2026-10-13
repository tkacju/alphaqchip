"""Exact maximum-likelihood decoding of a small detector error model (an independent check).

For a DEM with few detectors, the joint distribution P(syndrome, observable mask) under the
DEM's independent mechanisms is computed exactly. A dynamic program runs over the mechanisms,
hyperedges included, using each error's full effect (its decomposition is ignored). From it:
- the optimal decoder: for each syndrome, the most likely observable mask;
- the exact logical failure probability of any decoder that depends only on the syndrome,
  found by decoding every syndrome once.

There is no sampling and no matching graph, so it shares no code with pymatching or with
:mod:`alphaqchip.qec.dem_matching`. The cost is 2^(detectors + observables) per mechanism,
so it is meant for d = 3 with one or two rounds (up to ~20 detectors).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import numpy.typing as npt

FloatArray = npt.NDArray[np.float64]


def joint_distribution(dem: Any, max_detectors: int = 20) -> FloatArray:
    """P[s, m]: the probability of syndrome ``s`` (bit k = detector k) together with net
    observable mask ``m``. Shape (2^detectors, 2^observables)."""
    n_det, n_obs = int(dem.num_detectors), int(dem.num_observables)
    if n_det > max_detectors:
        raise ValueError(f"{n_det} detectors > max_detectors = {max_detectors}")
    size = 1 << (n_det + n_obs)
    prob = np.zeros(size)
    prob[0] = 1.0
    idx = np.arange(size)
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = float(inst.args_copy()[0])
        s = m = 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                s ^= 1 << int(t.val)
            elif t.is_logical_observable_id():
                m ^= 1 << int(t.val)
        flip = (s << n_obs) | m
        if flip == 0 or p <= 0.0:
            continue
        prob = (1.0 - p) * prob + p * prob[idx ^ flip]
    return prob.reshape(1 << n_det, 1 << n_obs)


def all_syndromes(n_det: int) -> npt.NDArray[np.uint8]:
    """Every syndrome as a (2^n_det, n_det) bit array, row s = the bits of s."""
    s = np.arange(1 << n_det)[:, None]
    return ((s >> np.arange(n_det)[None, :]) & 1).astype(np.uint8)


def predictions_to_masks(pred: npt.NDArray[Any]) -> npt.NDArray[np.int64]:
    pred = np.asarray(pred, dtype=np.int64).reshape(len(pred), -1)
    return np.asarray((pred << np.arange(pred.shape[1])[None, :]).sum(axis=1))


def failure_probability(joint: FloatArray, masks: npt.NDArray[np.int64]) -> float:
    """Exact logical failure of a decoder that predicts mask ``masks[s]`` for syndrome s."""
    return float(1.0 - joint[np.arange(len(masks)), masks].sum())


def optimal_failure(joint: FloatArray) -> float:
    """Exact failure of the maximum-likelihood decoder (a lower bound for every decoder)."""
    return float(1.0 - joint.max(axis=1).sum())


def decode_all(dem: Any, matching: Any, joint: FloatArray) -> npt.NDArray[np.int64]:
    """The decoder's mask for every possible syndrome (probability > 0). A syndrome it cannot
    decode (no perfect matching, e.g. from a dropped hyperedge) gets -1, counted as a failure.
    Impossible syndromes get 0; they carry no probability."""
    masks = np.zeros(joint.shape[0], dtype=np.int64)
    rows = np.flatnonzero(joint.sum(axis=1) > 0.0)
    synd = all_syndromes(int(dem.num_detectors))[rows]
    try:
        masks[rows] = predictions_to_masks(matching.decode_batch(synd))
    except ValueError:
        for r, s in zip(rows, synd, strict=True):
            try:
                masks[r] = predictions_to_masks(matching.decode(s)[None, :])[0]
            except ValueError:
                masks[r] = -1
    return masks


def failure_with_undecodable(joint: FloatArray, masks: npt.NDArray[np.int64]) -> float:
    ok = masks >= 0
    return float(1.0 - joint[np.flatnonzero(ok), masks[ok]].sum())


def decoder_failure(dem: Any, matching: Any, joint: FloatArray | None = None) -> float:
    """Exact failure of a pymatching decoder on ``dem``, by decoding every possible
    syndrome."""
    joint = joint_distribution(dem) if joint is None else joint
    return failure_with_undecodable(joint, decode_all(dem, matching, joint))
