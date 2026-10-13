# The d = 3 correlated-error decoder artefact: fix, reproduction, audit (Gate 0, WS1)

Date: 2026-10-13.

**Code:**
- `alphaqchip.qec.dem_matching`: the corrected matching graph and the switch;
- `alphaqchip.qec.exact_ml`: an exact maximum-likelihood decoder for small DEMs;
- `scripts/gate0_decoder_audit.py`.

**Data:** `docs/experimental_gate0/data/decoder_correction.json`, 37 s.

**Tests:** `tests/unit/test_dem_matching.py` (9 tests).

**Tags:** [N] numerical (this work); every number here is exact or reproduced from a stored
seed.

## 1. What was wrong

`pymatching.Matching.from_detector_error_model` (pymatching 2.4.0) adds every graphlike DEM
component as an edge. It merges edges with the same detectors by combining their
probabilities, but **keeps the observable label of the first one in DEM order**. This was
checked directly: `error(0.001) D0 L0` followed by `error(0.1) D0` gives an edge with fault
ids {0}; the reverse order gives {}.

With the island's nearest-neighbour ZZ channel at d = 3, a ZZ pair times a single Z on the
third qubit of a logical string is a logical operator. The ZZ and the single Z therefore have
the same symptom and opposite labels. Stim lists them in this order (the Phase IV
`independent_qec.json`, `d3_artefact`):

```
error(0.0001) D0          <- ZZ, listed first: its label is kept
error(0.0119981) D0 L0    <- the common single Z
```

The decoder therefore mis-corrected the most common data error on that boundary.

## 2. The fix

**The ML merge.** `dem_matching.merge_dem` groups the components by symptom (one or two
detectors). For each symptom it computes exactly, by a dynamic program over the mechanisms:
- the probability that an odd number of them fire;
- the observable mask that is most likely given that the edge fires.

The graph is built with these labels (`mode="ml"`, the default).

**What it keeps from pymatching:**
- components with more than two detectors, or with none, are dropped, as pymatching drops
  them;
- edge order is first appearance, as pymatching uses.

**Legacy mode.** `ALPHAQCHIP_DECODER=legacy` (or `mode="legacy"`) restores pymatching's own
construction, so every historical output can be reproduced.

**Wired into every DEM-based matching construction:**
- `qec.pymatching_adapter` (two sites);
- `qec.correlated`;
- `qec.nv_rt_register`;
- `phase2.leakage`;
- `phase4.island_sampler` (two sites);
- `scripts/arch_adversarial.py`, `deep_simulation_qec.py` (two sites),
  `verify_best_results.py` and `phase4_independent_qec.py`.

Its own `d3_artefact` listing stays explicitly legacy.

`phase4.frames` (its own majority-label graph) and `phase4.coherent_rep` (a hand-built
repetition graph) never used the DEM merge.

## 3. Minimal reproduction (exact, no sampling)

**Setup:** d = 3 X memory, one round, data Z 6.6e-3 plus ZZ 1e-4, nothing else. The DEM has
four conflicting boundary symptoms, and on two of them pymatching keeps the wrong label.

| decoder | logical failure per shot |
|---|---|
| pymatching's merge (legacy) | **1.983e-2** |
| corrected merge (ml) | **1.357e-3** |
| optimal syndrome-table decoder (`exact_ml`) | 1.357e-3 |

The artefact inflates the failure **14.6x**. The corrected graph equals the optimal decoder
here.

## 4. Three independently implemented decoders

### 4.1 Exact comparison, d = 3

All numbers are exact over every syndrome [N, part B].

| noise | rounds | optimal | corrected | legacy | legacy / optimal |
|---|---|---|---|---|---|
| minimal (Z + ZZ) | 1 / 2 | 1.357e-3 / 2.710e-3 | = optimal | 1.983e-2 / 3.887e-2 | 14.6 / 14.3 |
| minimal, no ZZ | 1 / 2 | 7.64e-4 / 1.53e-3 | = optimal | = optimal | 1 |
| island base (with ZZ) | 1 / 2 | 7.006e-3 / 1.234e-2 | 7.207e-3 / 1.283e-2 (1.03 / 1.04 x optimal) | 4.084e-2 / 4.599e-2 | 5.8 / 3.7 |
| island, no ZZ | 1 / 2 | 6.434e-3 / 1.122e-2 | 6.627e-3 / 1.170e-2 | identical to corrected | 1.03 / 1.04 |
| standard depolarising (no ZZ) | 1 / 2 | 1.036e-2 / 2.016e-2 | 1.076e-2 / 2.129e-2 | identical to corrected | 1.04 / 1.06 |

**Readings:**
- **Without label conflicts the fix changes nothing.** Legacy and corrected failures are
  equal to 1e-12.
- **With conflicts the corrected matching is within 3-4 % of the optimal decoder.** That
  residual is MWPM's ordinary suboptimality, also present without ZZ.

### 4.2 Independent simulator

Phase IV's frame simulator has its own circuit, schedule, frames and graph. It is compared
with Phase IV's seeds and shots (island base, d = 3, 3 rounds, 100k shots) [N, part E]:

| decoder | per round |
|---|---|
| frame simulator (committed) | 6.16e-3 |
| Stim + pymatching merge (committed; rerun legacy: identical, 5173 errors) | 1.79e-2 |
| Stim + corrected merge | **6.42e-3** |

The frame simulator and the corrected Stim pipeline agree to within 1.3 combined standard
errors. Without ZZ, both modes give 5.73e-3 (1698 errors each).

## 5. Census: which pipelines were affected

Part C ran the label-conflict check on every circuit builder that feeds a matching decoder.
Every channel was switched on, because conflicts depend on which mechanisms exist, not on their
size.

| builder (used by) | d = 3 | d >= 5 |
|---|---|---|
| `arch.qec_sim.surface_memory` with ZZ > 0 (arch Stage 3 and adversarial, `phase2.leakage`, Phase III island LRU, `phase4.island_sampler`) | **2 of 12 conflicting symptoms mislabelled** | none |
| `arch.qec_sim.repetition_memory` with ZZ > 0 (arch Stage 3) | **3 of 6 mislabelled** | none |
| the same builders with ZZ = 0 | none | none |
| `qec.correlated.build_memory` (strict screens), x / z, tailored or not | none | none |
| `scripts/deep_simulation_qec.build` | none | none |
| `qec.stim_adapter.build_memory_circuit` (`StimMatchingEstimator`) | none | none |
| `qec.nv_rt_register.build_css` (room-temperature NV register), 1-3 rounds | none | none |
| `scripts/verify_best_results.build_circuit` (PR #9; prerequisite of PR #12's phase-0 audit) | none | none |

**Why only d = 3:**
- at d = 3, a two-qubit ZZ and one single-qubit error form a weight-3 logical operator;
- at d = 5, a logical operator needs at least three mechanisms, so no two parallel
  mechanisms can differ by a logical operator.

**A direct check of d = 5:** the Stage 3 baseline at d = 5 gives 635 errors in 64,512 shots in
both modes.

## 6. The historical points, rerun

Each point was rerun with its original seed and shots [N, part D]:
- **legacy mode reproduced all 25 committed d = 3 points exactly** (errors and shots);
- the corrected values below use the same seeds;
- Lambda 3->5 uses the committed d = 5 value, which is unchanged (§5).

| point | committed d = 3 (per round) | corrected d = 3 | Lambda 3->5 committed | **Lambda 3->5 corrected** | Lambda 5->7 committed (unchanged) |
|---|---|---|---|---|---|
| Phase II plausible baseline (`qec_validation.md` rows 2, 4) | 1.88e-2 | 6.82e-3 | 6.48 [6.13, 6.85] | **2.35 [2.21, 2.50]** | 2.08 [1.95, 2.22] (pooled) |
| Phase III repair at 25 nm, every round (`nc60_leakage_repair.md` §3.1) | 2.23e-2 | 8.85e-3 | 5.05 | **2.01 [1.89, 2.13]** | 1.90 [1.74, 2.06] |
| Stage 3 baseline, surface (`arch_program/data/stage3.md`, `adversarial.md`) | 1.63e-2 | 5.26e-3 | 8.22 | **2.65 [2.36, 2.98]** | 2.73 |
| Stage 3 plausible best, surface | 1.29e-2 | 3.51e-3 | 12.81 | **3.49 [3.13, 3.88]** | 3.42 |
| Stage 3 crosstalk ZZ 1e-3, surface | 2.23e-2 | 1.11e-2 | 4.25 | **2.11 [1.89, 2.35]** | 2.05 |
| Stage 3 T2n 17 ms, surface | 2.38e-2 | 9.71e-3 | 5.50 | **2.25 [1.99, 2.53]** | 1.91 |
| Stage 3 baseline, repetition | 9.40e-3 | 1.72e-3 | 5.95 | **1.09** | 0.74 |

All 11 Stage 3 scenarios, in both codes, are in the JSON.

**Readings:**
- **Every corrected Lambda 3->5 now matches Lambda 5->7 within its interval or close to
  it.** The "pre-asymptotic" explanation in Phases II and III was wrong. The large ratio was
  the artefact, not small-distance physics.
- **The repetition code's Lambda 3->5 of 4-12 was entirely artefact.** Corrected, it is about
  1 (0.65-1.4), in line with its already reported 5->7 and 7->9 values of 0.7-0.8.

## 7. What is not affected

**Every d >= 5 number.** This includes:
- Lambda 5->7 and 7->9 in Phases II-IV and the architecture program;
- every island verdict (Phase III 1.9-2.0, Phase IV 1.3-1.7, both from d = 5-9).

**Pipelines with no conflicts at any distance:**
- the discovery engine's Lambda = p_th / p_eff, whose threshold calibration
  (`surface_code_calibration.json`) uses standard depolarising noise without ZZ;
- the strict screens;
- the room-temperature NV register;
- the deep-simulation tables.

**Phase IV's island tables:** their d = 3 columns carry the artefact, and Phase IV already used
only d >= 5.

## 8. Regression tests (`tests/unit/test_dem_matching.py`)

1. pymatching's merge is order-dependent and the ML merge is not. If pymatching changes its
   rule, this test fails and the audit must be redone.
2. The ML merge drops and splits components exactly as pymatching does.
3. The `ALPHAQCHIP_DECODER` switch works; an explicit mode wins; invalid values are rejected.
4. The minimal reproduction, exactly: legacy 1.983e-2; corrected = optimal = 1.357e-3.
5. Without conflicts (standard noise; Z only), legacy = corrected exactly.
6. Island noise, exactly: optimal <= corrected <= 1.05 x optimal; legacy > 3 x optimal.
7. The exact distribution agrees with Stim's circuit sampler (200k shots, within 4 sigma).
8. The frame simulator agrees with Stim + corrected matching at d = 3 (within 4 sigma), and
   legacy is > 2x worse.

## 9. Limitations

- **The corrected graph is still MWPM** (3-4 % above optimal at d = 3). Correlated matching
  (`enable_correlations` in pymatching 2.4) and erasure-aware decoding are separate upgrades
  and are not used here.
- **The exact decoder is limited to about 20 detectors** (d = 3, two rounds). The d >= 5
  statements rest on the census and the identity check, not on exact decoding.
- **The census used representative parameters.** The conflict structure depends only on
  which channels are non-zero, and all were. A new builder must be added to the census.
