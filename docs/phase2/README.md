# Phase II: physics-constrained architecture discovery

Date: 2026-10-12. Branch `phase2-discovery`, based on PR #13 (70c34c2). Nothing is merged.

**Outcome.** No room-temperature architecture reaches break-even with demonstrated physics.
- **At 300 K the binding term is identified:** readout back-action on stored nuclear data.
  A cheap experiment (E1) decides whether it can be suppressed.
- **The 5 K N@C60 island** keeps Lambda ≈ 2.1 (1.73 after the trajectory correction) under
  ten hypotheses, and fails without a leakage-reduction unit.
- No positive Lambda was manufactured. The decision table is in `experimental_decision.md`.

## Documents

| document | content |
|---|---|
| [no_go_audit.md](no_go_audit.md) | the eight PR #12 / #13 no-go claims, re-derived with their corrected scope |
| [sic_benchmarks.md](sic_benchmarks.md) | PL6 full-text evidence, Hamiltonians, the register benchmark and its validation |
| [architecture_comparison.md](architecture_comparison.md) | candidates A (PL6), B (NV-13C), C (N@C60 island); the constrained search |
| [qec_validation.md](qec_validation.md) | the eight QEC metrics, reported separately; Stim vs full-manifold trajectories |
| [prototype_specifications.md](prototype_specifications.md) | P-B (300 K), P-A (fallback), P-C (5 K); the M1/M4a reassessment |
| [experimental_decision.md](experimental_decision.md) | decision table, gates, lean path, risks |
| [review.md](review.md) | second-opinion review of the Phase II conclusions |

## Code and data

| script | output (`docs/phase2/data/`) | runtime (8-core laptop) |
|---|---|---|
| `scripts/phase2_reproduce.py` | `reproduction.json` (PR #12 / #13 outputs re-run from their own commits) | ~1 h |
| `scripts/phase2_audit_memory.py` | `audit_memory.json` (e-n Lindblad memory, items 1-2) | ~15 min |
| `scripts/phase2_audit_qec.py` | `audit_qec.json` (leakage, correlated readout, items 5-6) | ~8 min |
| `scripts/phase2_sic_benchmark.py` | `sic_benchmark.json` (config `configs/phase2/sic_pl6_register.yaml`) | ~2 min |
| `scripts/phase2_candidates_ab.py`, `..._grid.py` | `candidates_ab.json`, `candidates_ab_grid.json` | ~2 min |
| `scripts/phase2_candidate_c.py` (`--refine`) | `candidate_c.json` (one-at-a-time hypotheses; refined decisive cases) | ~10 + 8 min |
| `src/alphaqchip/phase2/trajectories.py` | `trajectory_crosscheck.json` | ~20 min |
| `scripts/phase2_archsearch.py` | `archsearch.json` (384 designs, filters, Pareto) | ~4 min |
| `scripts/phase2_backaction_whatif.py` | `backaction_whatif.json` | ~6 min |
| `scripts/phase2_qec_metrics.py` | `qec_metrics.json` (needs candidate_c, archsearch, A/B, trajectories) | ~6 min |
| `scripts/phase2_rounds_slope.py` | `rounds_slope.json` (boundary-free eps; needs qec_metrics) | ~4 min |

**Run** from the repository root:
`PYTHONPATH="$PWD/src" python scripts/<script>.py`.

**Modules:** `alphaqchip.phase2` (`en_memory`, `readout`, `readout_corr`, `leakage`,
`spectators`, `sic`, `trajectories`, `metrics`).

**Tests:** `tests/unit/test_phase2.py` (21 regression tests). These establish implementation
consistency, not physical validity.

**Evidence:**
- `configs/evidence/sic.yaml`: about 20 PL6 records from two full texts;
- `nc60.yaml`: 3 abstract-level photostability records;
- `nv_diamond.yaml`: 1 abstract-level protected-pair record;
- 104 records in total, 85 usable as parameters.

## Provenance

| item | value |
|---|---|
| base commit | 70c34c2 |
| Python / numpy / scipy / stim / pymatching / pyyaml | 3.12.4 / 2.5.3 / 1.18.1 / 1.16.0 / 2.4.0 / 6.0.3 |
| seeds | each script states its own; summary in `qec_validation.md` §7 |
| tolerances | reproduction rtol 1e-9 / atol 1e-12; benchmarks 2 sigma; statistics 95 % |
| determinism | rerunning `phase2_qec_metrics.py` and `phase2_candidate_c.py --refine` reproduced every stored number exactly |
