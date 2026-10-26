# M4a lab protocol: the nitrogen nuclear memory of N@C60-type molecules at 5-20 K

> **Status note (Experimental Gate 0, 2026-10-13).** Brown 2011's "~94 % with BB1" is the +X state fidelity with BB1 microwave pulses, not a process fidelity (`docs/experimental_gate0/fullerene_gate.md` section 1). The specification is refined in `docs/experimental_gate0/m4a_specification.md`: storage-manifold 14N, a transfer error budget, a short rf pi, and swap-floor thresholds. The original text below is kept.

Date: 2026-10-13.

**Code:** `alphaqchip.phase4.m4a_model`. **Script:** `scripts/phase4_m4a.py`.

**Data:** `docs/phase4/data/m4a.json`.

**Tags:** [V] measured, [D] derived, [N] numerical (this phase), [A] assumption, [—] missing.

## 1. What is already measured (and was overlooked in Phases II-III)

**Brown et al., Phys. Rev. Lett. 106, 110504 (2011), arXiv:1011.5157** [V]:
- **Sample:** 15N@C60, dilute (2.5e15 cm^-3) in a C60 matrix, HPLC-purified, degassed. X-band
  (0.35 T), helium-flow cryostat.
- **15N T2n = 135 +- 13 ms at 10 K** (stored in the m_S = +1/2 manifold; Hahn-type nuclear
  echo).
- **T2n in the m_S = +-3/2 manifolds:** "of similar order" at low temperature. The authors
  infer one mechanism acting on all manifolds.
- **Temperature dependence:**
  - T2n ~ 0.6 T1e at 50-80 K (slow jump);
  - below 50 K a secondary mechanism limits T2n to ~130 ms;
  - T1e reaches seconds.
- **Transfer:** two-way electron <-> 15N transfer process fidelity 0.88, ~0.94 with BB1
  composite pulses.
- **Coupling:** the nuclear-nuclear dipolar coupling is << 25 Hz (instantaneous-diffusion
  test).

**Consequences:**
- The Phase II/III M4a "go" criterion (T2n >= 17 ms; 0.1 s for margin) **is already met for
  pristine 15N@C60 in a C60 matrix at 10 K.**
- The Phase II/III slow-jump prediction (|3/2> : |1/2> storage ratio 2.33) **does not describe
  the low-temperature regime**, where both manifolds show similar T2n.
- The island's swap error (1.2e-3 [A]) **sits far below the only measured transfer.** The
  measurement is ensemble, X-band, with hard pulses; a single-molecule value is missing [—].

## 2. Specimens: what exists, and do not transfer results between them

| specimen | status | source | what is measured |
|---|---|---|---|
| 14N@C60, 15N@C60 (pristine) | **exists**; ion implantation (fill ~1e-4) plus HPLC purification (> 99 % claimed) [V] | academic implantation groups; a commercial sale of 200 ug for ~$32k is reported in the press (Designer Carbon Materials, an Oxford spin-off) | 15N T2n 135 ms at 10 K (C60 matrix) |
| dilute N@C60 in a C60 matrix (unpurified implanted material) | **exists**; the natural M4a host (Brown's sample type) | same | as above |
| N@C60-C9H8O derivative (D' = 17.17 MHz, 14N) | **exists as a powder in one laboratory** (Chen et al., NUDT, ChemRxiv) | collaboration only | room-temperature T1 174-273 us, Hahn T2 7.63 us [V]; nothing at 5-20 K [—] |
| 15N-labelled derivative | **not reported**; chemically plausible (15N@C60 plus the same addition) | would need synthesis | — |
| deuterated derivative (the island's material, H1) | **hypothetical** | — | — |

**Rule.** Pristine-C60 numbers (a near-isotropic cage, no zero-field splitting) must not be
used for the derivative (D' = 17 MHz, lower symmetry, an organic addend with 1H) without a
measurement. M4a measures the derivative and runs pristine 15N@C60 in parallel as the
calibrated control.

## 3. Protocol (pulsed EPR/ENDOR, 5-20 K)

**Instrument:**
- X-band pulsed EPR with an ENDOR resonator (e.g. Bruker E580 class), helium-flow cryostat
  4-20 K;
- W-band optional, for orientation selection in powders;
- TWT amplifier (80 ns pi) and a ~500 W RF amplifier (10 us 15N pi).

**Samples:**
- (a) pristine 15N@C60 in C60, 1e15-1e16 cm^-3 (control);
- (b) the derivative, diluted in a deuterated glass (toluene-d8 or CS2) at two concentrations
  10x apart;
- (c) pristine 14N@C60 (the isotope comparison).
- Degassed (O2 removed), quartz tubes.

| step | measurement | sequence | discriminates |
|---|---|---|---|
| 1 | field-swept echo; identify m_I lines (15N: 2 lines, A = 22 MHz; 14N: 3 lines, A ~ 15.9 MHz) and the satellite powder pattern of the derivative | 2-pulse echo | spectral assignment |
| 2 | T1e and T2e at 5, 7, 10, 15, 20 K | inversion recovery; Hahn echo with the theta2 dependence (instantaneous diffusion) | electron relaxation, concentration |
| 3 | nuclear Rabi in each m_S manifold | Davies ENDOR with variable RF length | RF calibration |
| 4 | **T2n in m_S = +-1/2** at 5, 10, 20 K | Brown 2011 transfer: electron coherence -> nuclear -> store 2 tau_n -> retrieve, phase-cycled | the main figure of merit |
| 5 | **T2n in m_S = +-3/2** (the island's storage manifold) | Brown 2011 SM: an RF pi/2 on the +3/2 manifold, store, RF pi/2, read by a selective electron echo | slow jump (ratio 2.33) vs common mechanism (ratio ~1) |
| 6 | **nuclear CPMG** (1, 2, 4, 8 refocusing pulses) at 10 K | step 4 with nuclear pi trains | quasi-static bath / instrument (gain >> 1) vs Markovian (gain ~ 1) |
| 7 | concentration series (2 dilutions) at 10 K | step 4 | intermolecular flip-flops (T2n ~ 1/C) |
| 8 | 14N vs 15N at 10 K | step 4 on samples (a) and (c) | quadrupole and moment effects |
| 9 | storage-state preparation fidelity in the powder | satellite pi pulses, then an echo population readout | the fraction of molecules shelved correctly (orientation spread) |
| 10 | T1n | Davies ENDOR recovery | upper bound on T2n |

## 4. Expected signatures under competing models (calibrated to Brown 2011; [N] `m4a.json`)

| model | T2n(1/2) at 5-20 K | T2n(3/2) / T2n(1/2) | nuclear CPMG gain | T2n at C/10 vs C | T dependence below 40 K |
|---|---|---|---|---|---|
| slow jump only (Phase II/III H2) | not limiting (> 1e3 s; Orbach extrapolation) | 2.33 | 1 | 1 | strong (Arrhenius) |
| bath spectral diffusion | ~0.13 s | 1 | ~10 [A] | 1 | none |
| intermolecular flip-flops | ~0.13 s | ~0.6 [A] | ~1.5 [A] | 10 | none |
| instrumental (field / RF phase) | ~0.13 s | 1 | ~30 [A] | 1 | none |

**The measured pristine plateau** (~130 ms below 50 K, similar in all manifolds) already
excludes "slow jump only" for pristine material at low temperature. M4a's steps 5-7 separate
the remaining three for the derivative.

## 5. Decision thresholds (the derivative, storage manifold, 5 K)

| outcome | decision |
|---|---|
| T2n >= 0.1 s, and the step 9 shelving fidelity >= 0.99 | **go:** the island's H2 is met with margin (the H2 value is 0.1 s) |
| 17 ms <= T2n < 0.1 s | **conditional:** the island fails its matched-memory test unless the storage time per round shrinks |
| T2n < 17 ms | **stop** the island programme |
| T2n(derivative) << T2n(pristine) | the addend (1H, zero-field splitting) is the cause; deuteration (H1) becomes the next test before any single-molecule work |

**Reported alongside:**
- T2n / T2n(pristine);
- the CPMG gain;
- the concentration slope;
- the electron-nitrogen transfer fidelity, to compare with the island's swap assumption.

## 6. Value of information, with explicit subjective priors [A] and sensitivity [N]

**Model:**
- **Prior:** log10 T2n of the derivative (storage manifold, 5 K) is normal, mean mu, sd s.
- **Avoided spend:** P(stop) x the cost of the gated programme step (single-molecule work,
  M4b and later).
- **Value per euro:** the avoided spend / the cost of M4a.

| prior (median, sd in decades) | P(stop) | P(conditional) | P(go) | value per euro (M4a EUR 15k, gated EUR 250k) |
|---|---|---|---|---|
| 80 ms, 0.5 (informed by pristine 135 ms, allowing for the addend) | 0.09 | 0.49 | 0.42 | **1.5** |
| 135 ms, 0.15 (if the target were pristine 15N@C60: already measured) | ~0 | 0.19 | 0.81 | ~0 |
| 30 ms, 0.8 (Phase III-like: P(stop) ~ 0.4) | 0.38 | 0.36 | 0.26 | 6.3 |
| full sensitivity grid (median 20-300 ms, sd 0.3-0.8, M4a EUR 10-40k, gated EUR 150-500k) | — | — | — | **6e-5 to 23 (median 1.1)** |

**Reading.** M4a's earlier "highest information per euro (~8)" depended on a pessimistic prior
that ignored Brown 2011. With an informed prior, M4a is worth doing only if:
- it is on the derivative (pristine material is already known);
- it includes the m_S, CPMG and concentration discriminators;
- it measures the transfer fidelity, which the measured ensemble value suggests is the
  island's real weak point.

**Cost:** EUR 10-20k is an estimate:
- spectrometer time, 5-10 days at academic or facility rates;
- helium;
- control sample synthesis or purchase.

The derivative itself depends on the NUDT collaboration [—]. **Quotes are required** for
spectrometer time, sample preparation and the pristine control.
