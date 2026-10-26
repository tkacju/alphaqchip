# Audit of PRs #12-#16 (Gate 0, WS1)

Date: 2026-10-13.

**Status.** All five PRs are open and stacked. **None is merged, and each needs its own
approval.**

**Evidence:**
- `gh pr view` (CI as of 2026-10-13);
- `docs/experimental_gate0/data/reproduction.json` (`scripts/gate0_reproduce.py`);
- the claim registry (`claim_registry.md`).

## 1. Status, CI and reproduction

| PR | branch (base) | head | scope | CI (`make check`: ruff, mypy, pytest with Stim) | reproduced on the Gate 0 code (legacy mode) |
|---|---|---|---|---|---|
| tkacju/alphaqchip#12 | rt-logical-qubit (device-screens) | f666c7d | room-temperature program: evidence base, NV / PL6 / N@C60 slices, gate v1, go/no-go | pass (2026-10-12, ~2 min) | phase-0 audit (with the PR #9 prerequisite chain): 101 numbers, 0 mismatches; C9H8O update: 86 numbers, 1 key only in the snapshot (`t2_scan_R4_C1`, written by no committed script; documented in Phase II) |
| tkacju/alphaqchip#13 | architecture-breakthrough (rt-logical-qubit) | 70c34c2 | architecture program: failure map, staged search, island, roadmap | pass (2026-10-12, ~2 min) | stage 1 / 2 / 3, search, adversarial, coherence opportunity: 10,569 numbers, 0 mismatches |
| tkacju/alphaqchip#14 | phase2-discovery (architecture-breakthrough) | 1f00c1e | Phase II: no-go audit, SiC PL6, candidates, QEC metrics | pass (2026-10-12, ~4 min) | candidates A/B, SiC benchmark, back-action, QEC metrics: 1,151 numbers, 0 mismatches |
| tkacju/alphaqchip#15 | phase3-closed-loop (phase2-discovery) | 7593580 | Phase III: protected pairs, encoded control, LRU, E1 | pass (2026-10-12, ~5 min) | optics validation, pair gates, pair QEC, E1 protocol: 2,577 numbers, 0 mismatches |
| tkacju/alphaqchip#16 | phase4-validation (phase3-closed-loop) | c0c668b | Phase IV: flag channel, NV control audit, independent QEC, E1, M4a | pass (2026-10-13, ~6 min) | NV control parts 1-4, E1, M4a: 2,235 numbers, 0 mismatches |

**Not rerun here** (10-70 min each), with their reproduction documented in the phase that
produced them:
- the island and flag-channel runs (#15 `island_lru`, `nc60_lru`; #16 `flag_channel`,
  `island_repair` G0-G7, `nv_control_part5`, `independent_qec`);
- #12's NV slice.

**ML-mode rerun** (the new default decoder). The only changes are in `arch_stage3`,
`arch_adversarial` and `phase2_qec_metrics`, and all 213 changed numbers are d = 3 points or
Lambda 3->5 (classified automatically).

## 2. Results superseded by later work

The full list, with successors, is in `claim_registry.md`. The headline items:

| PR | result | status | superseded by |
|---|---|---|---|
| #13 | island Lambda 2.4-2.7 (projection without leakage) | superseded | Phase II 2.08 -> Phase III 1.9-2.0 -> Phase IV 1.3-1.7 |
| #13 | every d = 3 point and Lambda 3->5 (Stage 3, adversarial) | artefact | G0-LAMBDA35-CORRECTED |
| #13 | M4a as "the linchpin" | superseded | P4-M4A-VOI (pristine T2n already measured) |
| #14 | d = 3 and Lambda 3->5 = 6.48 | artefact | G0-LAMBDA35-CORRECTED (2.35) |
| #14 | model-internal break-even at d = 7 | superseded | P4-ISLAND-BREAKEVEN |
| #15 | LRU inducing <= 2e-4 leakage | superseded | P4-FLAG-RESIDUAL, P4-ECHO-DEPHASING |
| #15 | island Lambda 1.9-2.0 | superseded | P4-ISLAND-LAMBDA |
| #15 | pair CNOT >= 4.4 % | superseded | P4-CNOT-AXIS, P4-INTERACTION-BOUND |
| #15 | 77 K phase-flip code within 10 % | refuted | P4-NV-REGISTER-77K |
| #15 | E1 ratio 0.0079; M4a value ~8 | superseded | P4-E1-RATIO -> G0-E1-DESIGN; P4-M4A-VOI |
| #16 | E1 ratio per block at a fixed number of blocks | superseded | G0-E1-DESIGN |
| #16 | E1 predictions from 200-repetition blocks | refined | G0-E1-BLOCK-CONVERGENCE |
| strict program | one-way transfer error 0.03 from "the BB1 two-way process fidelity" | superseded | G0-SWAP-CONSTRAINT |

## 3. Merge order and conditions (a recommendation, not an action)

- **Order.** The stack merges bottom-up, #12 then #16 and finally the Gate 0 PR, each after
  its own review.
- **Code impact of Gate 0.** It changes the default decoder. Its own PR therefore carries:
  - the legacy switch;
  - the reproduction evidence;
  - the status notes on the affected historical documents.
