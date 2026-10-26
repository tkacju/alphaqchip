# No-go audit of PR #12 and PR #13

Phase II. Date: 2026-10-12. Branch `phase2-discovery` (based on PR #13, 70c34c2).

Each claim below is restated with its exact assumptions, the counterexamples, the numerical
tests and its corrected scope.

**Tags:**
- [M] measured, with the reference and an evidence record;
- [C] computed here, with the script named;
- [A] assumption;
- [H] hypothesis.

**Data:** `docs/phase2/data/` (`audit_memory.json`, `audit_qec.json`, `reproduction.json`,
`trajectory_crosscheck.json`).

## 0. Reproduction of the PR #12 and PR #13 numbers

Script: `scripts/phase2_reproduce.py` → `reproduction.json`.

**Method.** Each PR head is exported by `git archive` into a scratch directory and its own
scripts are rerun there. Every number is compared with the committed snapshot (relative
tolerance 1e-9, absolute 1e-12; wall-time keys skipped).

| output | numbers compared | max deviation | non-numerical differences |
|---|---|---|---|
| PR #13 stage 1 / 2 / 3 / search / adversarial / coherence opportunity | 2958 / 1576 / 973 / 1994 / 275 / 2793 | 0 | none |
| PR #12 NV slice | 3749 | 0 | parameter keys added after the snapshot; commit string |
| PR #12 C9H8O update | 86 | 0 | `t2_scan_R4_C1`, which no committed script writes (an ad-hoc block; `arch_phase1_audit.py` regenerates the same values) |
| PR #12 phase-0 audit | 101 | 0 | none, after rebuilding the chain (below) |
| PR #12 platform slices | 774 | 0 | parameter keys added after the snapshot |

**Reproducibility gap, now closed.** `rt_phase0_audit.py` reads
`results/verification/verification.json`, a git-ignored output of PR #9's
`verify_best_results.py`, and `rt_platform_slices.py` reads the phase-0 output. PR #12 is
reproducible only by running that chain: `verify_best_results` → `rt_phase0_audit` →
`rt_platform_slices`.

The harness now runs the chain itself (`PREREQUISITES` in `phase2_reproduce.py`), in a fresh
export, and gets identical numbers.

## 1. "Molecular nuclear T2 cannot exceed electron T1" (PR #13, rule F1)

**Model** (`alphaqchip.phase2.en_memory`):
- the exact coupled electron-nuclear Lindblad dynamics: S = 1/2, 1 or 3/2 with I = 1/2 or 1;
- the full hyperfine tensor in the laboratory frame, plus ZFS and nuclear Zeeman;
- electron relaxation jumps (Delta m = +-1, optionally +-2), and electron and nuclear pure
  dephasing;
- storage protocols: passive, nuclear echo, heralded (electron checked at the end), and driven
  (spin-locked electron, Omega up to 1 GHz, with quasi-static detuning noise).

The metric is the coherence magnitude of the stored qubit. A deterministic phase counts as
calibrated out.

**Validation of the model** (both limits exact):
- **Slow jumps** (A tau >> 1): T2n = 1 / Gamma_exit of the storage level. For S = 1/2 this is
  2 T1 (200 us at T1 = 100 us).
- **Fast jumps** (A tau << 1): motional narrowing, T2n = 1 / (a^2 T1) with a = 2 pi A / 2.
  This holds from 1 ns to 0.1 ns.

**Results:**

| system | storage | T2n | tag |
|---|---|---|---|
| N@C60-C9H8O, 295 K (T1 = 174 us, slow component) | passive in \|+1/2> | 49.7 us (0.29 T1) | [C] |
| | passive in \|+3/2> | 116 us (0.67 T1) | [C] |
| | with Delta m = +-2 at half rate | 107 / 155 us | [C] |
| | nuclear echo | no gain (jumps are random) | [C] |
| | heralded at 2.2 ms | herald 0.25, conditional coherence ~0 (several jumps) | [C] |
| | driven, no detuning noise, Omega = 0.1 / 0.3 / 1 GHz | 4.5 ms / 50 ms / 0.56 s | [C] |
| | driven, measured bath (124 kHz rms) | 3.7 us / 15 us / 58 us | [C] |
| N@C60, 5 K (T1 = 0.34 s) | passive in \|+1/2> / \|+3/2> | 97 ms / 227 ms | [C] |
| | driven, 12.6 kHz bath | 37 us / 0.14 ms / 0.52 ms (worse than passive) | [C] |
| PL6 (S = 1), 29Si, electron in m_s = -1 | passive | 3 T1 / (1 + r): 146-564 us for T1 = 146-188 us, r = gamma/Omega in {0, 1, 2} | [C] |
| | measured stored-entanglement lifetime | 244 +- 17 us; nuclear Bell 296 +- 21 us | [M] Ren 2026 |
| NV, 13C, dark, T1 = 6 ms | passive in m_s = 0 | 9 ms (= 1 / (2 Omega)) for A = 20 kHz to 2 MHz | [C] |
| NV, 13C under illumination | fast electron dynamics | > 1 s measured | [M] Maurer 2012 |

**Corrected scope.** "T2n <= T1e" is not a theorem. It holds as T2n ≈ 1 / Gamma_exit(storage
level) for passive storage in the slow-jump regime (A T1 >> 1). For S = 3/2 this is tighter than
PR #13 assumed (0.29-0.67 T1).

It is violated whenever the electron's effective dynamics are fast compared with the
hyperfine coupling:
- demonstrated at room temperature for NV-13C under illumination (Maurer 2012, > 1 s);
- modelled here for coherent driving.

**PL6 check.** Both PL6 nuclear lifetimes (296 +- 21 us and 244 +- 17 us, electron in
m_s = -1) are reproduced within 2 sigma by the slow-jump prediction 3 T1 / (1 + r), with one
fitted r:
- r ≈ 0.6-0.76 for T1 = 146-149 us;
- r ≈ 1.03-1.22 for T1 = 188 us.

This is a consistency check of the passive bound with r fitted (`sic_benchmark.json`). The
independent test is to park the electron in m_s = 0, where the prediction is 1.5 T1 for any r.

**Why driving fails, analytically.** Under spin locking the residual nuclear shift is
A m' delta / Omega. At Omega = 1 GHz that is 3.3 % of the detuning delta (A = 22.25 MHz,
m' = 3/2).
- The 5 K bath (12.6 kHz) gives a 420 Hz shift and a Gaussian 1/e time of
  sqrt(2) / (2 pi x 420 Hz) = 0.54 ms (computed: 0.52 ms).
- The room-temperature bath (124 kHz) gives 4.1 kHz and 55 us (computed: 58 us).
- At room temperature with the 5 K bath the computed value is 2.24 ms. The electron jumps
  (174 us) average the shift, which is motional narrowing again.

Beating T1e = 174 us at room temperature needs delta_rms ≲ 40 kHz at Omega = 1 GHz
(≈ 4 kHz at 100 MHz), or an echo that refocuses the static part. Continuous driving at
>= 100 MHz for milliseconds is itself beyond demonstrated microwave driving (heating), so the
route is closed in practice. At 5 K, passive storage (0.1-0.23 s) already covers the readout
window.

## 2. "Room-temperature molecular readout needs >= 1.1 ms" (PR #13, rule F1)

Script: `alphaqchip.phase2.readout`.

| layer | content | number | tag |
|---|---|---|---|
| demonstrated | single N@C60 detected by NV DEER at 4.7 K; no single-shot readout; at 300 K the features vanish | n/a | [M] Pinto 2020 |
| tested optical conditions | conventional NV readout through DEER mapping (3 nm, 3.85 MHz), eps = 0.5 % | 10.5 / 3.1 / 1.0 / 0.3 ms at 0.03 / 0.1 / 0.3 / 1 photons per shot | [C] |
| | spin-to-charge conversion (0.32 error per shot [M]; shot duration unknown, 100 us assumed) | 3.0 ms | [C] + [A] |
| physical bound, direct readout | must finish before the electron leaves its level: t <= eps / Gamma_exit | 0.25 us at 295 K (eps = 0.5 %) | [C] |
| physical bound, QND via the molecule's own nucleus | t <= eps T1n; T1n from electron-flip-driven flip-flops (A_perp, field) | T1n = 25.5 s (0.34 T), 2.2 s (0.1 T), 0.55 s (0.05 T), so not limiting | [C] |
| sensor speed | one dipolar mapping takes >= 1 / (2 J) | 130 ns at 3 nm | [C] |
| unmeasured alternatives | 10-100x photon collection, faster spin-to-charge shots, photocurrent readout, several sensors per molecule | each would shorten the readout proportionally; none demonstrated for molecules | [H] |

**Corrected scope:**
- The 1.1 ms is a technology figure (non-resonant NV readout at 0.3 photons per shot). It is
  not a physical lower bound.
- Direct readout of the N@C60 electron at room temperature is physically excluded: 0.25 us is
  below any single-shot sensor.
- Readout through the molecule's own nucleus (QND chain) is not excluded by physics. Its
  binding constraints are:
  - the data waiting during the readout window (passive storage 50-116 us, item 1);
  - photostability (item 3);
  - NV readout technology (ms).

## 3. "Pinto 2020 implies irreversible photodestruction" (PR #13, rule F2)

**Evidence:**
- **Pinto 2020 [M]** (full text): at 300 K under the readout laser, "all side peaks
  disappeared, leaving a broad, featureless central dip". At 4.7 K the signal was stable for
  weeks. The authors give two candidate mechanisms: a photoreaction forming a radical, and
  thermally assisted fast dephasing of an intact spin.
- **Ensemble photostability (abstract-level** [M, abstract]; not parameters):
  - complete decay within minutes under high-power CW 532 nm, much less under pulsed 532 nm,
    with the temperature dependence open (Eckardt et al., Carbon 95, 601 (2015));
  - a pyrrolidine adduct lowers the photolytic stability (Liu et al., CPL 508, 187 (2011));
  - UV decomposition is strongly solvent dependent (Farrington et al., ECS Trans. 35, 113
    (2011)).

**Corrected scope:**
- **Established:** NV-DEER detection of a single N@C60 under CW green readout failed at 300 K,
  and CW 532 nm degrades N@C60 ensembles within minutes.
- **Not established:** irreversibility in general; the dependence on wavelength, duty cycle,
  host and temperature; and the behaviour of C9H8O-type adducts (likely less stable, per the
  pyrrolidine result).
- **The PR #13 rule changes** from "rejected at 300 K" to "conditional: photostability under
  the actual readout illumination". It is contradicted for CW 532 nm and untested for pulsed,
  near-infrared or low-duty readout (experiment M4c).
- **This does not reopen room-temperature QEC for N@C60.** Items 1 and 2 still require data
  storage beyond 50-116 us.

## 4. Thermal relaxation transferred between materials and hosts

| system | T1 at room temperature | host | tag |
|---|---|---|---|
| N@C60 | 120 us | crystalline C60 | [M] Toth 2008 (library) |
| N@C60 | ~120 us (T2 80 us ≈ 2/3 T1) | CS2 solution | [M] Morton 2006 |
| N@C60-C9H8O | 174-273 us | powder | [M] Chen 2026 |
| N@C60 on diamond | not measured at 300 K (4.7 K only) | surface | [M] Pinto 2020 |
| PL6 | 149 / 146 / 188 / 85 us | bulk / 200 nm film / waveguide / 2 nm alkene-terminated | [M] Li 2022; Hu 2024; Li 2025 |
| PL6 | 3.9 us | 2 nm under oxide | [M] Li 2025 |
| NV | 5.4-6 ms | bulk | [M] Jarmola 2012; Cambria 2023 fit |

**Corrected scope.** T1 values carry a factor-2 host uncertainty at room temperature, and up to
40x within a few nm of a surface (PL6). The T^2.2 (above 20 K) and T^1.3 (5-20 K) laws of the
derivative were measured in powder only; for a device host they are assumptions [A].

The 5 K island's sensitivity to a 10x shorter T1: Lambda 1.85 → 1.87 (both at 24k/16k shots,
+-0.35 each, so the same within statistics; `candidate_c.json`). Its storage error is not dominated by electron T1 at 5 K. The room
temperature verdicts scale directly with T1.

## 5. Ideal leakage removal

Earlier models:
- PR #10-#12 (`qec.correlated`) returned leaked molecules ideally every round;
- PR #13 Stim did not track leakage (it counted it as depolarising error).

Simulation: `alphaqchip.phase2.leakage` (FlipSimulator):
- leaked qubits persist and scramble their partners;
- leaked measurements are random;
- seepage by relaxation; LRU efficiency eta;
- a stationary start.

5 K island, with CZ leakage 7.2e-5 (4 nm) and seepage 9.3e-4 per round:

| LRU per round | stationary leaked fraction | Lambda (5→7), 4 nm | 5 nm |
|---|---|---|---|
| none | 32 % | < 1 (scrambled, 0.27-0.5 per round) | < 1 |
| 1 % | ~3 % | 1.06 | 0.93 |
| 10 % | 0.3 % | 1.77 | 1.48 |
| 50 % | 0.06 % | 1.96 | 1.98 |
| ideal | ~0 | 2.42 | 2.35 |

**Corrected scope.** Without a leakage-reduction unit the 5 K molecular island fails. An LRU of
about 50 % efficiency per round recovers most of the ideal Lambda. No LRU has been designed or
demonstrated for S = 3/2 molecular qubits. This is a tenth hypothesis (H10), and the most
critical one.

## 6. Independent readout shots

Simulation: `alphaqchip.phase2.readout_corr`. Majority of 5-9 resonant shots, with:
- NV charge-state ionisation (Markov);
- charge-resonance heralding or not;
- molecular flips during the sequence.

| case (m = 5, p_shot = 0.074) | readout error | Lambda (5→7) |
|---|---|---|
| independent shots + molecular flip | 0.49 % | 2.48 |
| ionisation 1e-3 per shot, unheralded | 0.63 % | 2.47 |
| ionisation 1e-3, CR-heralded | 0.48 % | 2.36 (statistics) |
| ionisation 1e-2, unheralded | 1.9 % | 2.08 |

**Corrected scope.** Correlated shot failures matter moderately (Lambda -15 % at 1e-2
ionisation). Charge-resonance heralding removes them. The molecular-flip floor
(t_read / Gamma_exit ≈ 2e-3) is already inside the 0.49 %.

## 7. Correlated spin jumps and idle spectators

Model: `alphaqchip.phase2.spectators`. Exact 32-level dynamics of an active molecule and a
parked same-class molecule holding data in its 15N.

| channel | result | tag |
|---|---|---|
| shared-line pi pulse on an unshelved parked molecule | stored coherence 0.0015: destroyed, at any distance | [C] |
| the same, parked electron shelved in \|+3/2> | 0.9999996: safe | [C] |
| shelved parked vs active same-class neighbour, 2 us window | coherence / active leakage: 0.07 / 5.6 % at 5.7 nm; 0.54 / 25 % at 6.9 nm; 0.94 / 5.6 % at 10 nm; 0.995 / 0.5 % at 15 nm; 0.9998 / 2.5e-4 at 25 nm | [C] |
| the same, different class (11.1 MHz apart) at 5.7 nm | 0.998 / 4e-4 | [C] |
| spectator electron jumps during gate windows | 5 K: about 1e-5 per window (escape 0.1-0.2 s); 295 K: several % per window (escape 50 us) | [C] |

**Corrected scope:**
- **Shelving is mandatory** but creates a resonant flip-flop with active same-class
  neighbours. Same-class molecules must stay about 25 nm apart whenever either is active.
- On a 4.3 nm lattice that means about 15 sub-layers per gate layer (two classes) and a
  323 us round. With a 15 nm exclusion, Lambda drops to 1.23.
- **Spectator jumps** are negligible at 5 K and fatal at room temperature.

## 8. Consistency of Lambda

| quantity | where | definition | is it Lambda? |
|---|---|---|---|
| threshold scale | PRs #6-#12 (`qec.calibration`) | p_th fitted for the design's noise mix / p_eff | no: distance to threshold |
| bound | PRs #10-#12 (strict) | the threshold scale with every unknown at its optimistic limit | no |
| "Lambda" in Stage 1 and the search | PR #13 | p_th (1.1 %, uniform noise) / p_eff (max over locations) | no: a proxy |
| Lambda in Stage 3 and adversarial | PR #13 | eps_L(d) / eps_L(d + 2) from Stim | yes |
| "Lambda ≈ 1.03-1.07" for N@C60 | PR #12 | eps_L ratios d = 3, 5, 7 | yes |

**Finding.** The PR #13 README and report quote "Lambda 2.4-2.7 (Stim), ~3.0 (simplest), 3.7
(best)". The first is a ratio. The other two are p_th / p_eff proxies, so the list mixes two
quantities.

**Corrected.** Phase II reports Lambda only as the ratio eps_L(d) / eps_L(d + 2), with
intervals. Threshold-scale proxies are labelled as such (`qec_validation.md`).

## 9. What the audit changes

| PR #13 conclusion | after the audit |
|---|---|
| room-temperature QEC closed by readout x T1 | Closed for N@C60 by data storage during readout (passive 50-116 us) plus unproven photostability; readout itself is not physically excluded (QND chain). Coherent-drive protection fails with the measured bath noise. |
| room temperature closed by measured photodestruction | Contradicted for CW 532 nm (Pinto; ensembles); untested for other illumination. Downgraded to a conditional. |
| 5 K island Lambda 2.4-2.7 | 2.08 [1.95, 2.22] (5→7, pooled) and 2.14 [1.83, 2.51] (7→9), with a 50 % LRU; boundary-free 2.16 / 2.04 (`qec_validation.md`). Fails without an LRU (0.92) or with the pessimistic joint assumptions (0.96). Trajectories show the Pauli model underestimates quasi-static errors 1.9-2.5x; with that correction Lambda is 1.73, so the uncorrected values are upper bounds. |
| "T2n <= T1e" | not a theorem; a passive slow-jump bound (0.29-0.67 T1 for S = 3/2), confirmed by the PL6 data |
