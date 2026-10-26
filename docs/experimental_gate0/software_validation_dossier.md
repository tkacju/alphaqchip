# Software validation dossier (WS6-E)

Date: 2026-10-13. For technical due diligence.

**What "validated" means here:**
- the code is tested;
- its numbers reproduce;
- it is cross-checked by a second implementation **by the same author**, or against
  published measurements.

**No third party has benchmarked any of it.** The external review gate is OPEN
(`review_package.md`).

## 1. The codebase

| item | value |
|---|---|
| repository | `tkacju/alphaqchip` (private; packaging marks it "Private :: Do Not Upload", proprietary licence) |
| size | ~49k lines of Python in `src/` (`alphaqchip`, `e1_analysis`) |
| tests | 610 collected on this branch (9 slow or network tests deselected by default) |
| CI | GitHub Actions `make check`: ruff, mypy (strict-typed defs), pytest with Stim and PyMatching. It passes on PRs #12-#16 (`pr_audit.md`) |
| environment | Python 3.12, numpy 2.5, scipy 1.18, stim 1.16, pymatching 2.4 (see `docs/experimental_gate0/data/reproduction.json` `meta`) |

## 2. Evidence of correctness, by component

| component | role | evidence | independent? |
|---|---|---|---|
| reproduction harness (`scripts/gate0_reproduce.py`, `phase2_reproduce.py`) | regenerate committed outputs | 16,719 numbers from 20 scripts of five PRs reproduce exactly (legacy mode); differences classified automatically | internal |
| `qec.dem_matching` (ML parallel-edge merge) | matching decoders from Stim DEMs | equals the exact optimal decoder on the minimal model; within 3-4 % of it on island noise; identical to pymatching where no labels conflict; agrees with an independent frame simulator | internal: three implementations by one author |
| `qec.exact_ml` | exact syndrome-table ML decoding (<= ~20 detectors) | agrees with Stim's circuit sampler (200k shots, 4 sigma) | internal |
| `phase4.frames` (Pauli-frame simulator) | an independent QEC simulator | agrees with Stim at d = 5-9, with and without leakage and repair | internal |
| `phase3.nv_optics` (NV optical cycle) | readout back-action | reproduces four published measurements (Maurer 2012 dark T2*; the illuminated scaling; Unden 2016; the NV- fraction) | against published data |
| `phase4.nv_control` (interaction bound, GRAPE, CRAB) | the room-temperature no-go | the bound is analytic (majorization); GRAPE gradients are checked against finite differences | internal |
| `e1_analysis` | pre-registered E1 analysis | 16 tests; Monte Carlo over 60 datasets: unbiased, 3-sigma coverage 100 %; misleading artefact scenarios never pass | internal; never run on real data |
| `registry` | claim and evidence bookkeeping | 10 tests; it catches the Brown 2011-type omission | internal |
| strict pipeline and device screens (PRs #6-#11) | earlier screening | earlier fixes recorded (`verify_best_results`: three optimistic model errors) | internal |

## 3. Defects found and corrected, with the cause recorded

| when | defect | effect | fix |
|---|---|---|---|
| Phase IV, Gate 0 | DEM merge kept the first parallel edge's observable label (pymatching 2.4 behaviour, not a pymatching bug in its own terms) | d = 3 errors 3-15x too high under the ZZ channel; Lambda 3->5 ~ 5-12 instead of ~2-3.5 | `qec.dem_matching`; legacy switch for reproduction |
| Gate 0 | exposure channels composed from 200-repetition blocks cut electron correlations | flip SQ rate 8.6 % low in the E1 predictions | one continuous block per exposure |
| Gate 0 | the BB1 +X state fidelity was read as a process fidelity | the one-way transfer error was quoted as 0.03 instead of ~0.06 (plain pulses) | registry correction; decomposition |
| Phase IV | Phase III's pair CNOT was coherently wrong (axis mismatch) | 0.28-0.88 fidelity | DD-only CNOT |
| Phase IV | a quasi-static phase was calibrated per noise realisation | hid 13 % dephasing | echo; complete channel |

## 4. What a due-diligence reviewer should know

- **There is no laboratory data, and no project measurement exists.** Physics outputs are
  model predictions ([N] in the registry), with stated hypotheses.
- **The "independent" checks are internal**, by the same author. The decoder and simulator
  cross-checks are strong for implementation errors. They are weak against shared modelling
  assumptions.
- **Reusable components** (§5) are small and generic.
- **The physics models are research code**, specialised to this project's systems.

## 5. Reusable components (candidates, none externally benchmarked)

| component | reuse | what external benchmarking would need |
|---|---|---|
| `qec.dem_matching` + `qec.exact_ml` | correct DEM-to-matching construction under correlated noise; exact small-code decoding for decoder testing | comparison on public benchmark circuits; review by decoder developers. The merge rule could also go upstream as a pymatching option (an outward action needing approval) |
| `e1_analysis` | template for pre-registered spin-physics analyses (frozen hashed criteria, controls as gates, artefact scenarios) | use on a real dataset by an independent group |
| `registry` + coverage check | claim provenance and literature-coverage auditing for research programmes | use by a second team on its own claims |
| reproduction harness | re-running committed analyses across a PR stack | none beyond use |
