# Deliverable E: simulations, verification and reproduction

Everything runs on a laptop (8 CPUs). The PyCCE runs need the separate CCE virtual environment.

## Simulations

| # | what | method | verification | output |
|---|---|---|---|---|
| 1 | audit of R4 and the derivative | the strict pipeline of PRs #10-#12 (`rt_c9h8o_update._variant`) | reproduces R4 = 1.43 | `phase1_audit.json` |
| 2 | coherence-order analysis | rates vs Delta m and Delta m^2; 20,000 lognormal resamples (+-10 %) | p = 1.10 (95 % CI 0.86-1.34) | `coherence.json` |
| 3 | OU bath fit to the Hahn T2 and CPMG n^0.62 | exact time-domain phase variance | cross-checked against the filter-function integral to 1e-5 (regression test) | `coherence.json` |
| 4 | CCE of the model C60-C9H8O solid | PyCCE through `spin/cce.py`; 1H, 2H and 13C baths; Hahn and CPMG | convergence below; a full rerun reproduces every value exactly | `coherence.json` |
| 5 | electron-bath consistency, clock transitions, levers, dense DD | K_ID half-width law; Hellmann-Feynman plus second-order curvature on the 12-level Hamiltonian | the clock curvature is cross-checked by the sign change of df/dB along tracked levels | `coherence_opportunity.*` |
| 6 | Stage 1: 13,789 design points | analytic error budgets, DSATUR class colouring, hexagonal bound, readout routes, nitrogen storage | the refactor into `designs.py` reproduces all rows identically | `stage1.*`, `stage1_rows.json.gz` |
| 7 | Stage 2: spectral gaps | first-order line positions per isotope and orientation | analytic gaps (2 D' - A, etc.) asserted in tests | `stage2.*` |
| 8 | Stage 2: two-molecule CZ | exact 16-level S = 3/2 pair with satellites, flip-flops and multi-tone pulses; virtual-Z frame calibrated once | ideal limit 1.3e-5; noisy frame fixed (regression test) | `stage2.*` |
| 9 | Stage 2: electron-nitrogen swap and storage back-action | exact eigenstates of the 12-level molecule; ENDOR matrix elements | enhancement matches A/(2 gamma_n B0) to about 30 % (test) | `stage2.*` |
| 10 | Stage 2: controllability and GRAPE | Lie closure with normalisation; GRAPE with Fréchet gradients | gradient check 2.4e-10; symmetric cluster 38 of 63 (test) | `stage2.*` |
| 11 | Stage 3: QEC memories | Stim 1.16 + PyMatching 2.4; rotated surface code (`memory_x`) and the repetition code; channels from Stages 1-2 | reproduces the uniform-noise calibration (4.25e-3 vs 4.26e-3 at p = 0.4 %, d = 3); boundary check with 3d rounds; Wilson intervals | `stage3.*` |
| 12 | discovery engine | coarse rejection, then NSGA-II, then Monte Carlo robustness | bit-reproducible across hash seeds; regression tests for loopholes | `pareto.*` |

## CCE convergence and structural sensitivity

From `coherence.json`. Hahn T2 of the proton bath, in us:

| variation | T2 (us) |
|---|---|
| base (a = 15.1 A, r_bath 25 A, r_dipole 8 A) | 16.73 |
| r_bath 35 A | 16.70 |
| r_dipole 6 / 10 A | 16.78 / 16.71 |
| second structure seed | 15.77 |
| lattice 16.0 / 18.0 A | 19.54 / 24.60 |
| addend geometry x0.9 / x1.1 | 19.28 / 7.75 |

**Reading:**
- The result is numerically converged (bath radius and dipole cut-off within 0.5 %).
- It is structurally uncertain: a factor of 3 across plausible structures. That uncertainty is
  carried as the lognormal sigma of 0.35 in the Monte Carlo, and as the 31-98 % "proton share"
  range of the Hahn rate.
- The CPMG-8 value (182 us) exceeds the CPMG-16 value (163 us). This non-monotonicity points to
  a time-grid artefact at long times, so the CCE CPMG values are about +-15 %.

## Bugs found and fixed in this phase, each with a regression test

| # | bug | effect | fix |
|---|---|---|---|
| 1 | S = 3/2 central pulse driven by S_x instead of (Omega/2) S_x | a 2 pi rotation; error 0.67 everywhere | drive (Omega/2) S_x |
| 2 | Lie closure without normalisation | a spurious full algebra for a symmetric cluster | normalise; reject norms below 1e-9 |
| 3 | GRAPE gradient check was a stub | no gradient verification | real finite-difference check, 2.4e-10 |
| 4 | noisy-CZ fidelity re-optimised the frame for every noise shot | quasi-static noise silently absorbed (5 nm: 4.7e-4 instead of 3.9e-3) | the frame is calibrated once, without noise |
| 5 | `molecule_t1` used the 5 K value up to 20 K | T1 overstated up to 6x at 10-20 K; a false 20 K feasible region (Lambda 2.2) | 1/T1 ~ T^1.3 from 5 to 20 K, as measured |
| 6 | search: back-action checked for one NV-molecule geometry | the optimiser hid data at the magic angle | worst-case angle |
| 7 | search: set() iteration order | results depended on the hash seed | insertion-ordered de-duplication |
| 8 | search: evidence gap omitted the single-molecule readout and 15N synthesis items | some designs looked closer to the evidence than they were | items added |

Also corrected, without tests:
- **Stage-1 island model.** It allowed 2.5-4 nm with a 5e-4 coherent error; Stage 2 showed 3 nm
  fails, so it was replaced by the simulated values.
- **Stage-3 d = 3 point.** Boundary-inflated with rounds = d; Lambda(5->7) and the 3d-round
  check are what is reported.
- **"Ceiling" label.** The per-temperature search table was relabelled; it is not a proven
  optimum.
- **Multiplexing radius in deliverable C.** It was taken from the spin-1/2 case; recomputed
  for S = 3/2.
- **OU fit at Hahn T2 above 2 ms.** Out of range; a documented slow-bath fallback is used.

## Reproduction

From the worktree root, with `PYTHONPATH=src` and the project's virtual environment:

```bash
python scripts/arch_phase1_audit.py
```
```bash
ALPHAQCHIP_CCE_PYTHON=../QChipAlpha/.venv-cce/bin/python python scripts/arch_coherence.py
```
```bash
python scripts/arch_coherence_opportunity.py
```
```bash
python scripts/arch_stage1.py
```
```bash
python scripts/arch_stage2.py
```
```bash
python scripts/arch_stage3.py
```
```bash
python scripts/arch_search.py
```
```bash
python -m pytest tests/unit/test_arch.py -q
```

Run times on the laptop:

| script | time |
|---|---|
| Stage 1 | 9 s |
| Stage 2 | 18 s |
| Stage 3 | 30 s |
| search | 15 s |
| CCE | about 2 min |
| audit | about 1 min |
