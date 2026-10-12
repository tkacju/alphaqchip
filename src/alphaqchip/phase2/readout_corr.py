"""Majority-vote readout with correlated shot failures (Phase II no-go audit, item 6).

**Why.** PR #13 assumed the m shots of a resonant NV readout fail independently: 6.8 % each,
for a majority-vote error of 0.5 % with m = 5-7. Two mechanisms correlate them:
1. **NV charge state.** NV- -> NV0 ionisation under resonant light. A dark NV gives "no
   photon" in every shot until it is recharged, so the vote is biased toward the dark outcome.
   With a charge-resonance (CR) check before each shot, a dark NV is heralded, and the shot is
   discarded and repeated at a time cost.
2. **The molecule's own relaxation.** A jump of the molecular electron during the sequence flips
   every later shot. Majority voting cannot undo it once it happens before the majority point.

**Model.** A per-shot Markov chain on the NV charge state (ionise with q_ion, recharge with
q_rec, or by a repump when heralded). The molecular state flips at a rate Gamma_exit, with the
flip time uniform over the readout. Monte Carlo over 10^5-10^6 sequences.
"""

from __future__ import annotations

from typing import Any

import numpy as np


def majority_readout(m: int, p_shot: float, q_ion: float, q_rec: float, p_flip_total: float,
                     heralded: bool, shots: int = 200_000, seed: int = 1, max_tries: int = 4
                     ) -> dict[str, Any]:
    """Error of the majority vote and mean number of shot attempts.

    ``p_shot``: intrinsic per-shot error with the NV bright (Robledo 2011: 0.068).
    ``p_flip_total``: probability that the molecule flips during the whole sequence.
    ``heralded``: a CR check detects a dark NV, recharges it (repump) and repeats that shot, up
    to ``max_tries`` per shot.
    """
    rng = np.random.default_rng(seed)
    truth = rng.random(shots) < 0.5
    flip_at = np.where(rng.random(shots) < p_flip_total, rng.integers(0, m, shots), m)
    dark = np.zeros(shots, dtype=bool)
    votes = np.zeros(shots, dtype=int)
    attempts = np.zeros(shots, dtype=int)
    for k in range(m):
        state = np.where(k >= flip_at, ~truth, truth)
        done = np.zeros(shots, dtype=bool)
        outcome = np.zeros(shots, dtype=bool)
        for _ in range(max_tries if heralded else 1):
            todo = ~done
            # charge dynamics before this shot
            ion = rng.random(shots) < q_ion
            rec = rng.random(shots) < q_rec
            dark = np.where(dark, ~rec, ion)
            attempts += todo
            if heralded:
                ok = todo & ~dark
                # a dark NV is detected and repumped (recharged) before the retry
                dark = np.where(todo & dark, False, dark)
            else:
                ok = todo
            noisy = rng.random(shots) < p_shot
            bright_out = np.where(noisy, ~state, state)
            # dark NV: always the "no photon" outcome (encoded as False)
            out = np.where(dark, False, bright_out)
            outcome = np.where(ok, out, outcome)
            done |= ok
        votes += outcome
    decided = votes * 2 > m
    err = float(np.mean(decided != truth))
    return {"m": m, "p_shot": p_shot, "q_ion": q_ion, "q_rec": q_rec,
            "p_flip_total": p_flip_total, "heralded": heralded, "error": err,
            "mean_attempts": float(attempts.mean())}
