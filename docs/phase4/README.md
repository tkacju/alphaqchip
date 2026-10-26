# Phase IV: independent physics validation and experimental readiness

Date: 2026-10-13. Branch `phase4-validation`, stacked on `phase3-closed-loop` (PR #15). Nothing
is merged. Phase I-III code and results are not modified; corrections are stated here.

## Outcome

**Room temperature (NV-13C):**
- **The no-go is stronger.**
  - Phase III's pair CNOT was coherently wrong (an axis mismatch, fidelity 0.28-0.88).
  - An interaction-cost lower bound, valid for any control that uses the hyperfine
    interaction, rules out an entangling gate within budget at 300 K for all 257 symmetric
    orbits.
  - Claim 3 (any architecture) is not established.
- **The protected memory remains a clean, testable prediction.** It also turned out to be
  state-dependent: a dark ZQ phase, a 0.009-0.035 pair/single ratio by exposure protocol.
- **E1 is lab-ready:** a 9.9 % register yield (7.3-12.6 %), 2-8 days of screening, 2-3 days of
  averaging, no post-selection, three pre-registered thresholds.

**5 K island (N@C60):**
- **Under the complete flag-reset channel the island keeps Lambda > 1 (1.3-1.7), but loses
  the Phase III margin.** The channel includes the measured NV initialisation, a physically
  specified NV-mediated molecular reset, the echo-corrected repair, the window dephasing,
  periodic repair and per-molecule flag tracking.
- **It reaches model-internal break-even only in the best protocol** (0.76-0.85 of the matched
  memory).
- **It loses break-even under the coherent-addition bound** (1.45x).
- **The decisive unmeasured quantities are single-molecule ones:** the swap, readout,
  placement and reset.

**Records corrected:**
- the 15N T2n is measured (135 ms at 10 K, Brown 2011), so M4a's value is prior-dependent;
- Lambda 3->5 ~ 5 was a decoder artefact;
- the 77 K NV claim fails with correct gates.

**External review gate: OPEN** (no external comments yet).

## Documents

| document | content |
|---|---|
| [critical_audit.md](critical_audit.md) | everything that changed; Task 1's eight questions; the island verdict; contradictions in the record |
| [molecular_reset_physics.md](molecular_reset_physics.md) | the complete repair channel: transfer tables, resets (NV optical, NV-mediated, measurement), Protocols A / A' / B, timing, requirement map |
| [alternative_nv_control.md](alternative_nv_control.md) | Task 2: three claims, axis mismatch, DD-only CNOT, controllability, interaction bound, azimuth Z_L, GRAPE / CRAB |
| [independent_qec_validation.md](independent_qec_validation.md) | Task 5: the independent simulator against Stim, the d = 3 artefact, exact coherent codes, the exact NV register round, dark states |
| [e1_lab_protocol.md](e1_lab_protocol.md) | Task 3: yield audit, screening, sequence, pulse table, predictions, thresholds, statistics |
| [m4a_lab_protocol.md](m4a_lab_protocol.md) | Task 4: specimens, the overlooked measurement, ENDOR protocol, signatures, thresholds, value of information |
| [external_review_package.md](external_review_package.md) | Task 6: three briefs, reproduction commands, comment template; the gate is OPEN |
| [experiment_budget_and_decision.md](experiment_budget_and_decision.md) | Task 7 and the final answers: funding order, stop criteria, unmeasured parameters, publication vs confidential |

## Code and data

| script | output (`docs/phase4/data/`) | runtime (laptop) |
|---|---|---|
| `scripts/phase4_flag_channel.py` | `flag_channel.json` | ~35 min |
| `scripts/phase4_island_repair.py G0 ... G7`, then `merge` | `island_repair_G*.json`, `island_repair.json` | 10-30 min per group |
| `scripts/phase4_nv_control.py part1 ... part5` | `nv_control_part1.json`, `nv_control_part2_part3_part4.json`, `nv_control_part5.json` | 2 min / 2 min / ~2 h |
| `scripts/phase4_independent_qec.py` | `independent_qec.json` | ~20 min |
| `scripts/phase4_e1.py` | `e1.json` | ~5 min |
| `scripts/phase4_m4a.py` | `m4a.json` | seconds |

**Run:** `PYTHONPATH="$PWD/src" python scripts/<script>.py [args]` from the repository root.

**Modules** (`alphaqchip.phase4`): `flag_channel`, `island_sampler`, `frames`, `coherent_rep`,
`nv_control`, `nv_register`, `e1_sequence`, `m4a_model`.

**Changes to earlier modules:** none. `nv_register.readout_channel` adds a `branch` argument.
Averaging the two readout-branch channels is valid only for branch-independent phases (ZQ).

**Tests:** `tests/unit/test_phase4.py` (13). They cover:
- the reproduction of the Phase III channel;
- the residual-flag inversion and the echo;
- the reset channels;
- the island Markov update;
- the independent simulator (noiseless, and against Stim);
- coherent vs frozen-Pauli;
- the interaction bound and controllability;
- GRAPE gradients;
- the DD-only CNOT;
- the dark state;
- the register round;
- the M4a model;
- E1 phase cycling.

They establish implementation consistency, not physical validity.

## Provenance

| item | value |
|---|---|
| base | phase3-closed-loop (PR #15 head 7593580) |
| Python / numpy / scipy / stim / pymatching / qutip | 3.12.4 / 2.5.3 / 1.18.1 / 1.16.0 / 2.4.0 / 5.3.1 |
| seeds | island 20261013 (+ group offsets); independent QEC 20261014; E1 7 (yield); M4a deterministic |
| literature inputs newly used | Brown et al. PRL 106, 110504 (2011); Robledo et al. Nature 477, 574 (2011); Abobeih et al. Nature 576, 411 (2019) (hyperfine and DFT agreement, context) |
| tags | [V] measured, [D] derived, [N] numerical (this phase), [A] assumption, [—] missing |
