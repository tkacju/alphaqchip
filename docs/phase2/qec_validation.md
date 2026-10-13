# QEC validation (Phase II, Task 5)

> **Status note (Experimental Gate 0, 2026-10-13).** The d = 3 value (1.88e-2) and Lambda 3->5 (6.48) in table rows 2 and 4 are a pymatching parallel-edge artefact, not "pre-asymptotic" behaviour. Corrected: d = 3 6.82e-3, Lambda 3->5 2.35 [2.21, 2.50] (`docs/experimental_gate0/decoder_correction.md`; claim P2-D3-LAMBDA35). Every d >= 5 number is unchanged. The original text below is kept.

Date: 2026-10-12. Branch `phase2-discovery`.

**Sources:**
- data: `docs/phase2/data/qec_metrics.json` (script `scripts/phase2_qec_metrics.py`), plus
  `candidate_c.json`, `trajectory_crosscheck.json`, `archsearch.json`;
- definitions: `alphaqchip.phase2.metrics`.

A threshold estimate is not fault tolerance. Nothing in this document is a demonstration;
every number is a simulation under stated hypotheses.

## 1. The eight quantities, defined separately

| # | quantity | definition |
|---|---|---|
| 1 | physical error, matched task and time | the best physical memory in the same platform, storing one qubit in the same basis for one QEC cycle |
| 2 | logical error per cycle | eps_L(d) = (1 - (1 - 2 P_fail)^(1/R)) / 2 from an R = d round memory experiment |
| 3 | logical error per matched time | eps_L(d) / t_cycle (per second) |
| 4 | suppression ratio | Lambda_d = eps_L(d) / eps_L(d + 2), 95 % interval by the delta method on the error counts |
| 5 | statistics | Wilson intervals; effective sample size = number of independent shots (no importance weights) |
| 6 | leakage and correlated faults | stationary leaked fraction; error shares from ablations (same model with the mechanism removed) |
| 7 | break-even | eps_L(d) below metric 1 (point and 95 % upper bound); "genuine" only against a demonstrated memory |
| 8 | predicted scaling | fit eps_L = C Lambda^(-(d+1)/2) over d >= 5, extrapolated; a prediction, not a demonstration |

**Never conflated.** p_th / p_eff (the threshold scale of PRs #6-#12 and the proxy of PR #13's
Stage 1 and search) is not Lambda. Where it appears it is labelled "threshold proxy" (§5).

## 2. Candidate C: the 5 K N@C60 island

All runs use the plausible baseline (H1-H10 at their central values; `architecture_comparison.md`
§3), the leakage-aware sampler, d rounds per distance-d experiment and the X-basis memory
(sensitive to the dominant Z errors).

| # | quantity | value |
|---|---|---|
| 1 | matched physical memory: one 15N in \|+>, electron shelved in \|3/2>, over 323 us | 2.33e-3 (t / (2 T2n) + t / (2 t_exit), T2n = 0.1 s [H2], t_exit = 0.227 s [C]) |
| 2 | eps_L per round, d = 3 / 5 / 7 / 9 | 1.88e-2 / 2.91e-3 / 1.47e-3 / 6.88e-4 |
| | pooled over two independent runs, d = 5 / 7 | 2.93e-3 / 1.41e-3 (200k / 128k shots) |
| 3 | logical error rate, d = 7 / 9 | 4.6 / 2.1 per second (round 323 us) |
| 4 | Lambda 3→5 | 6.48 [6.13, 6.85]: pre-asymptotic, not used |
| | Lambda 5→7, pooled | **2.08 [1.95, 2.22]** (the two runs: 2.19 [2.00, 2.41] and 1.97 [1.80, 2.16]) |
| | Lambda 7→9 | **2.14 [1.83, 2.51]** |
| 5 | errors / shots | d3 8154 / 150k; d5 1436 / 100k (+ 1459 / 100k); d7 654 / 64k (+ 598 / 64k); d9 197 / 32k |
| 6 | stationary leaked fraction | 5.7e-4 (with a 50 % per-round LRU [H10]) |
| | share of eps_L from leakage (ablation) | 12 % at d = 5, 29 % at d = 7 |
| | share from correlated ZZ crosstalk (ablation) | 17 % at d = 5, 28 % at d = 7 |
| 7 | break-even, model-internal | d = 7: 1.41e-3 < 2.33e-3; d = 9: 6.9e-4 (upper 7.9e-4) < 2.33e-3. Achieved in the model, at 95 % |
| | break-even, genuine | **not defined.** No single-molecule memory has been demonstrated, so metric 1 rests on H2 and on the same storage channel as the code |
| 8 | fit over d = 5, 7, 9 | Lambda_fit 2.06; break-even from d = 7; 1e-6 per round at d ≈ 29 (prediction) |
| | out-of-sample check | the d = 5, 7 fit predicted 7.5e-4 at d = 9; the simulation gave 6.9e-4 [6.0e-4, 7.9e-4] |

**Boundary-free check** (`scripts/phase2_rounds_slope.py` → `rounds_slope.json`). Per-round
errors from R = d memories include the preparation and final-readout boundary. Taking eps from
the slope between R = d and R = 3d cancels it:

| d | eps (R = d) | eps (slope) | 95 % |
|---|---|---|---|
| 5 | 2.91e-3 | 3.16e-3 | [2.95e-3, 3.37e-3] |
| 7 | 1.47e-3 | 1.46e-3 | [1.31e-3, 1.61e-3] |
| 9 | 6.88e-4 | 7.17e-4 | [5.89e-4, 8.46e-4] |

Lambda from the slopes is 2.16 [1.91, 2.46] (5→7) and 2.04 [1.67, 2.54] (7→9), consistent with
the R = d values. The boundary term does not bias the conclusion.

**Leakage and correlated faults grow with distance:**
- 12 % → 29 % for leakage, 17 % → 28 % for ZZ crosstalk;
- removing either raises Lambda 5→7 to 2.44 [2.19, 2.71] or 2.29 [2.06, 2.54];
- with both present, Lambda still holds at d = 9 (2.14), but the growing shares are the first
  place a larger simulation should look for a Lambda roll-off.

**Decisive cases** (refined, 100k / 64k shots):

| case | Lambda 5→7 | eps_L(7) | matched physical | break-even (model) |
|---|---|---|---|---|
| no LRU | 0.92 [0.91, 0.93] | 0.24 | 2.3e-3 | no |
| ideal LRU | 2.43 [2.20, 2.70] | 1.1e-3 | 2.3e-3 | yes |
| pessimistic joint | 0.96 [0.94, 0.98] | 0.041 | 1.0e-2 | no |
| best plausible joint | 3.10 [2.62, 3.67] | 3.9e-4 | 7.7e-4 | yes |

## 3. Stim against full-manifold trajectories

`alphaqchip.phase2.trajectories` runs exact state-vector trajectories of a 5-molecule
phase-flip memory:
- 4 levels per molecule (1024 states), so leakage to \|±3/2> is kept;
- the CZ from the real dipolar evolution;
- Gaussian pulses with D';
- quasi-static detuning per molecule and shot.

It is compared with the same circuit in Stim using the Pauli-twirled channels of the same
gates (leakage folded in as depolarising).

| case | rounds | trajectories | twirled Stim | ratio |
|---|---|---|---|---|
| 3.5 nm, coherent gate errors only | 3 | 0.016 ± 0.002 | 0.0102 | 1.6 |
| 4.3 nm, coherent only | 3 | 0.0017 ± 0.0007 | 0.0020 | 0.8 (consistent with 1) |
| 4.3 nm, sigma 150 kHz, no idle | 3 | 0.079 ± 0.005 | 0.033 | 2.4 |
| 4.3 nm, sigma 150 kHz | 3 | 0.062 ± 0.005 | 0.033 | 1.9 |
| 3.5 nm, sigma 60 kHz | 3 | 0.038 ± 0.004 | 0.015 | 2.5 |

**Reading.** At the baseline pitch (4.3 nm) with coherent gate errors only, the twirl is
adequate. When quasi-static detuning dominates, it underestimates the 3-round error 1.9-2.5x:
the detuning is the same for every gate of a shot, so its errors add coherently, and the
twirl destroys that coherence.

**Correction applied.** The island's quasi-static gate term was scaled by 2.5, the worst ratio
observed:
- Lambda 5→7 drops to **1.73 [1.60, 1.86]**;
- eps_L(7) rises to 2.23e-3 (upper 2.38e-3) against the matched 2.33e-3;
- **so model-internal break-even at d = 7 is no longer significant at 95 %.**

The uncorrected Stim numbers in §2 are therefore upper bounds on performance. The corrected
run is the more conservative reading.

## 4. Candidates A and B: single-distance codes

Neither has a distance family. A star register has one electron ancilla. A family would need
inter-register links, which no design here specifies physically (filter F4). So metrics 4 and
8 are undefined, not 1.

| design | 1: matched physical | 2: eps per round | 3: per second | 7: break-even |
|---|---|---|---|---|
| B: NV 300 K, 100x [W], improved init [W], +1 decoupling [W], phase-flip-3 | 6.8e-4 (illuminated 13C) | 3.3e-3 (upper 3.4e-3) | 1.2 | no (margin 0.21) |
| B: the same with [[5,1,3]] | 1.44e-3 | 2.5e-2 | 4.3 | no (0.058) |
| B: the same design at 250 / 200 / 137 K | 6.8e-4 | 3.0e-3 / 2.7e-3 / 2.2e-3 | | no (0.23 / 0.25 / 0.32) |
| A: PL6, strongly coupled data, NV back-action proxy | | saturated | | no |
| A: PL6, weak data [W], 100x [W], improved [W], decoupled [W] | 6.8e-4 | 9.8e-3 | 3.6 | no (0.069) |
| A: PL6, zero back-action (conditional; unphysical for MHz data) | 2.5e-2 (stored Bell, 12 us) | 1.8e-4 | | would be yes: shows the verdict hinges on back-action |

**Leakage and correlation for A and B** are inside the sampler:
- electron +1 leakage, from initialisation and thermal jumps, per shot;
- readout back-action is common to all data (one electron), so it is correlated by
  construction.

**What would change B's verdict** (`backaction_whatif.json`, `architecture_comparison.md` §2).
Scaling the readout back-action variance on the data:
- x0.1: the phase-flip memory reaches margin 0.99 at 100x and 2.35 at 10x;
- x0.01: [[5,1,3]] reaches 1.69 (100x) and 2.03 (10x);
- each needs improved initialisation and +1 decoupling as well.

These are what-ifs, not results: they locate the binding term.

**Statistics:**
- eps per round is fitted over 1-3 rounds;
- the upper bound comes from Wilson intervals on 60k-200k test shots;
- the lookup decoder is trained on separate shots.

## 5. Threshold proxies (not Lambda)

| number | origin | what it is |
|---|---|---|
| 3.0 ("simplest"), 3.7 ("best") | PR #13 Stage 1 and search | p_th (1.1 %, uniform noise) / p_eff: a threshold proxy |
| "bound" values of PRs #10-#12 | strict pipeline | the threshold scale with unknowns at their optimistic limits |
| 2.4-2.7 | PR #13 Stage 3 (Stim) | a ratio. Reproduced here as the ideal-LRU case (2.43), without spectators or the trajectory correction |

## 6. Evidence needed before any logical-qubit claim

1. A measured physical memory in the same device (metric 1 from data, not from H2).
2. A memory experiment at two distances or more with eps_L(d + 2) < eps_L(d) beyond the 95 %
   interval. For an island: d = 3 and d = 5 at minimum, i.e. 17 and 49 molecules.
3. eps_L per round below that measured memory over the same time (genuine break-even), in the
   basis that the dominant noise attacks.
4. Leakage measured per round, with the leakage-reduction or erasure mechanism operating.
5. A full-manifold or experimental check that the decoder's error model is not optimistic (§3).

None of the five exists today for any candidate.

## 7. Provenance

| item | value |
|---|---|
| base commit | 70c34c2 (PR #13 head); Phase II work on `phase2-discovery` |
| Python / numpy / scipy / stim / pymatching / pyyaml | 3.12.4 / 2.5.3 / 1.18.1 / 1.16.0 / 2.4.0 / 6.0.3 |
| seeds | metrics 20261015 (+d); refined candidate C 21 (`phase2_candidate_c.py --refine`); one-at-a-time C 5; archsearch 20261014; candidates A/B 20261012, grid 20261013; audit QEC 11 (leakage), 3 (readout) |
| shots | metrics d3/5/7/9: 150k/100k/64k/32k; refined C 100k/64k; archsearch train 120k / test 60k |
| tolerances | reproduction: rtol 1e-9, atol 1e-12; benchmarks: 2 sigma; statistics: 95 % |
| determinism | every sampler is seeded. Rerunning `phase2_qec_metrics.py` reproduced the d = 3-9 error counts exactly. `phase2_candidate_c.py --refine` reproduced all 65 numbers of the stored refinement with zero deviation (`phase2_reproduce.compare`) |
