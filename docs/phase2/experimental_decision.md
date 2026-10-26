# Experimental decision (Phase II)

Date: 2026-10-12. Branch `phase2-discovery`. It builds on:
- `no_go_audit.md`, `sic_benchmarks.md`, `architecture_comparison.md`;
- `qec_validation.md`, `prototype_specifications.md`.

## Summary

1. **No architecture reaches break-even at room temperature with demonstrated physics.**
   - The best 300 K design (NV-13C) is 4.8x short of the best room-temperature memory, even
     with three what-ifs.
   - **The binding term is now identified:** readout back-action on the stored nuclear data.
   - With it reduced >= 10x (e.g. protected nuclear pairs), plus heralded initialisation, +1
     decoupling and 10x collection, the model passes break-even: margin 2.35 for the
     phase-flip memory, and 2.03 for [[5,1,3]] at 100x suppression.
2. **The 5 K N@C60 island is the only architecture with a distance family and Lambda > 1:**
   - 2.08 [1.95, 2.22] (5→7), 2.14 [1.83, 2.51] (7→9), and 1.73 after the trajectory
     correction;
   - all conditional on ten hypotheses;
   - it fails without a leakage-reduction unit, which does not exist for S = 3/2 molecules.
3. **The next spend should buy measurements, not fabrication:**
   - room-temperature back-action calibration (NV: BX1; PL6: S2);
   - an LRU design study plus ENDOR (M4a) for the island.

   No positive Lambda has been manufactured. The success criterion met is "a rigorously
   identified decisive experiment".

## Decision table

| question | answer | confidence |
|---|---|---|
| **Best 300 K architecture** | **NV-13C star register (candidate B):** weakly coupled (~20 kHz) data, a 13C or nitrogen readout nucleus, repetitive QND readout. Break-even in the model requires four capabilities: (1) back-action variance on the data <= 0.1x the rate model (phase-flip) or 0.01x ([[5,1,3]]); (2) initialisation leakage <= 1e-3; (3) +1-sojourn decoupling; (4) about 10x collection. More collection is not automatically better: at 100x the shorter round faces a stronger matched-time memory, so the phase-flip margin at 0.1x is 0.99 there. None is demonstrated at 300 K. | Medium (validated sampler; back-action model within about 2x of Unden 2016) |
| **Best 250 K fallback** | **No material gain from cooling:** the same NV design gives 0.30 % vs 0.33 % per round (margin 0.23 vs 0.21), because back-action, not T1, binds. The useful fallback is the **SiC PL6 room-temperature memory milestone (P-A: S1-S3)**: demonstrated entanglement transfer into a 0.24-0.30 ms nuclear memory, extended with the first measurement of PL6 readout back-action. | High that cooling to 250 K does not help; Medium on P-A's value |
| **Best 5-10 K architecture** | **N@C60 nuclear-memory island (candidate C):** deuterated derivative, 15N memory, NV-DEER readout, 25 nm same-class exclusion, 323 us rounds. Lambda 2.08 [1.95, 2.22] / 2.14 [1.83, 2.51], or 1.73 [1.60, 1.86] with the trajectory correction. Established cryogenic platforms (NV-13C and SiC divacancy registers) are the benchmark it must beat; they were not re-simulated here. | Low-Medium (ten hypotheses; H10 decisive) |
| **Current logical-error performance** | **Nothing demonstrated.** Simulated: <br>• C: eps_L(9) = 6.9e-4 per round (upper 7.9e-4), below the matched single-15N memory 2.3e-3 — **model-internal** break-even (T2n is a hypothesis); 2.2e-3 at d = 7 after the trajectory correction (not significant). <br>• B: 0.33 % per 2.76 ms against 0.068 % (no). <br>• A: saturated with strongly coupled data. | High (as simulations of stated models) |
| **Remaining critical physical uncertainty** | **300 K:** readout back-action on stored nuclear coherence (NV dwell statistics; PL6 photophysics, unmeasured), and whether protected pairs suppress it >= 10x. **5 K:** a leakage-reduction or erasure mechanism for S = 3/2 (H10); the 5 K 2H bath (H1); crosstalk isolation (H8); 15N T2n (H2). | High that these are the binding unknowns |
| **Cheapest discriminating experiment** | **BX1:** data-13C coherence vs number of QND readout blocks on an existing room-temperature NV register, for a single 13C and a pair-encoded one. Prediction for A_zz = 20 kHz: 1/e after about 100 blocks of 200 repetitions (about 50 with the Unden-implied scale). Pair suppression >= 10x keeps 300 K open; < 10x closes NV room-temperature QEC in this class. Weeks; about EUR 10-30k if contracted. **PL6 S2** (laser pulses during the stored 29Si Bell state) is the equivalent test for SiC: days to weeks on existing samples. | Medium-High |
| **Feasibility of fabrication** | **NV register:** feasible today (electronic-grade diamond, 15N implantation, register screening). 10x collection needs photonic structures at or beyond the state of the art. Pair-encoded data needs screening (or 13C enrichment). **PL6:** S1-S3 need no new fabrication. **Island:** not feasible with demonstrated techniques (4.3 nm placement with orientation control, an NV per ancilla, an LRU). | Medium |
| **Exact next engineering milestone** | **E1: measure readout back-action on stored nuclear coherence at 300 K.** It is the single quantity that decides both room-temperature candidates: NV (BX1) and PL6 (S1 + S2). Deliverable: the decay constant per readout block for a single nucleus and for an A_zz-matched pair, with the model's predictions as pre-registered targets. **In parallel for 5 K:** the H10 LRU and erasure design study (desk), then M4a. | High that E1 is the right next step |

## What changed from PR #13

| PR #13 | Phase II |
|---|---|
| Room-temperature QEC closed by readout x T1 and photodestruction | Closed for N@C60 by storage during readout. Photodestruction is downgraded to a conditional. NV room-temperature QEC is limited by back-action, which may be suppressible: a decisive experiment is specified |
| "T2n <= T1e" as a physical rule | Not a theorem: a passive slow-jump bound (0.29-0.67 T1 for S = 3/2), consistent with the PL6 data. Fast-jump and driven regimes violate it |
| Island Lambda 2.4-2.7 (Stim) and 3.0 / 3.7 | 3.0 / 3.7 were threshold proxies. With leakage, 2D spectators and readout: 2.08 / 2.14, 1.73 with the trajectory correction; < 1 without an LRU |
| M1 + M4a (EUR 40-80k) decide the program | Necessary, not sufficient: the H10 LRU study must run in parallel, and M4a's go threshold rises from 17 ms to about 0.1 s for margin |

## Decision gates [Reversible until fabrication]

| gate | when | continue if | stop if |
|---|---|---|---|
| G1: room temperature (E1) | about month 2 | single-nucleus back-action within 2x of the model **and** pair suppression >= 10x (NV), or S2 shows survivable PL6 back-action | suppression < 10x and PL6 back-action scrambles in one repetition: room-temperature QEC in both register classes is closed; keep the room-temperature memory work (P-A) as a product line, not QEC |
| G2: island (H10 + M4a + M1 at 5 K) | about month 3 | an LRU or erasure mechanism >= 10 % per round; T2n >= 17 ms (>= 0.1 s for margin); 5 K bath < 3x the CCE prediction | any of the three fails (computed thresholds, `prototype_specifications.md`) |
| G3: first device | after G1 or G2 | a full register spec with every interface measured | [Hard to Reverse] fabrication spend |

## Lean path

For a small team:
1. **E1 through a partner lab.** One room-temperature NV setup; BX1 single-13C plus a pair, if
   one is found in the existing register map. About 4-6 weeks.
2. **The H10 desk study in-house:** model leakage-to-erasure conversion with the existing
   leakage sampler (an `erasure` flag on leaked qubits detected by a satellite DEER check).
   About 2-4 weeks, no lab cost.
3. **Defer** M1 measurement 5 (deuteration synthesis, EUR 40-60k), M2 (orientation) and all
   fabrication until G1 and G2.

## Risks and blind spots

- **The models share building blocks.** The NV optical-cycle model sets both candidate B's
  back-action and the PL6 proxy. If it is wrong by more than 2x, both verdicts move. E1
  measures it directly.
- **Ideal-selectivity CROTs** in the NV register are a bound. Real crosstalk would worsen
  every B number, and the small-A_zz route in particular.
- **The island's twirled model** is optimistic for quasi-static noise (1.9-2.5x at 3 rounds).
  The full trajectory model covers only 5 molecules.
- **Search scope.** The constrained search covered 384 designs in one grammar. Untested
  outside it: photonic links, other readout physics, isotope-engineered hosts, other colour
  centres. No universal impossibility is claimed.

## Fundraising and IP lens

**Strengthens:**
- A quantitative, falsifiable room-temperature design target: back-action suppression >= 10x
  plus three named capabilities.
- Cheap, pre-registered decisive experiments (E1, H10) instead of open-ended fabrication.

**Complicates:** any "room-temperature quantum computer" headline. The honest claim is "the
binding physics is identified and testable in weeks".

**IP watch:**
- protected-pair data storage during readout in room-temperature registers;
- leakage-to-erasure conversion for S = 3/2 molecular islands.

Both are possibly novel design elements. Check prior art before disclosure; Reiserer 2016
covers protected pairs cryogenically.
