# E1 partner protocol: a protected 13C-pair memory under repeated NV readout at room temperature

**CONFIDENTIAL.** Share only after a signed NDA and the IP and export-control review in
`collaboration_gating.md`. The public-safe summary is `one_pager_public.md`.

**Version:** 1.0 (Gate 0), 2026-10-13. It supersedes the measurement design of
`docs/phase4/e1_lab_protocol.md`, which is kept as history.

**Status:**
- **No laboratory has agreed to run E1, and none has been contacted.**
- **No quotation and no data exist.**
- The cost (EUR 10-30k) is a planning estimate.

**Pre-registration:**
- `src/e1_analysis/criteria/e1_criteria_v1.json`, SHA-256
  `b19474b12aa76b5219cc4c2e491b1b3b0f99c9cd3378f311938aa6015cb479d7`, frozen by commit
  9f497e9 on branch `experimental-gate0`, before any data.
- Analysis: `python -m e1_analysis analyze <dataset>`. The package needs only numpy and scipy
  and contains no architecture code.

**Tags:** [V] measured (cited), [N] model prediction (this project), [A] assumption, [—] not
known.

## 1. Hypothesis and competing explanations

**H (protection).**
- Two 13C nuclei at symmetry-equivalent lattice sites of one NV have equal A_zz.
- Their zero-quantum (ZQ) coherence is therefore insensitive to the electron's m_s during the
  random optical cycling of repeated readout.
- It should decay per readout repetition far more slowly than the single-quantum (SQ)
  coherence of the same nuclei.
- **Prediction [N]:** R = (ZQ back-action rate) / (SQ back-action rate) = 0.0093 (flip
  protocol, site 1478, 0.5 T).

**H' (interference).**
- The members' transverse hyperfine couplings point in directions rotated by dphi, so their
  readout-induced leakage amplitudes interfere.
- Leakage depends on the ZQ phase, with a dark phase at dphi + 180 degrees.
- **Prediction [N]:** <Z_a Z_b> after 20,000 repetitions is higher by +0.178 (+0.160 after a
  0.9 mapping contrast) at ZQ phase 240 degrees than at 0 degrees (site 1478).

**Prior art** (from the repository's evidence library; it narrows the novelty to room
temperature, optical-readout back-action and the dark phase):
- Reiserer et al., PRX 6, 021040 (2016): a decoherence-protected two-13C subspace survives
  > 1000 entangling attempts with electron resets in a cryogenic network node.

| competing explanation | signature | what separates it |
|---|---|---|
| intrinsic (dark) nuclear dephasing, not readout back-action | ZQ and SQ decay with the laser blanked | laser-off control on every rate setting; back-action = on - off |
| a spurious mapped signal that needs no nuclear preparation (e.g. mapping crosstalk) | a non-decaying "ZQ" signal | RF-off control (gate G1) |
| a receiver-independent offset (readout, normalisation) | a constant offset | receiver alternation in every ZQ and ZZ setting (G2) |
| DQ or SQ leaking through imperfect phase cycling | a phase-dependent residual | four-phase cycle; quadrature fit; model-adequacy gate G7 |
| the "pair" is accidental (A_zz differ), so no protection | R ~ 1-2 | the T1 test itself; optional asymmetric-pair register |
| a saturated single-nucleus decay makes a misleading ratio | SQ at its floor | matched dynamic range (SQ fitted to gamma n <= 1.6) and gate G5 |
| drift of laser, field, focus or temperature | run-to-run trends | interleaving, per-run references, half-split rate test (G6) |
| charge-state dynamics differing between settings | contrast changes | pooled-reference normalisation; ratios of rates are contrast-free |

## 2. Register: what to find and how many NVs to screen

**Target:**
- one NV in natural-abundance (1.1 % 13C) electronic-grade CVD diamond;
- one C3v-symmetric 13C pair with |A_zz| 5-10 kHz and A_perp 5-12 kHz;
- model sites: orbit 1478 (6.03 / 10.86 kHz, dphi = -120 degrees) and orbit 1419
  (7.2 / 5.0 kHz).

**Modelled yield [N]** (`docs/phase4/data/e1.json`):
- 9.9 % of NVs (7.3-12.6 % under the model errors tested);
- 17-30 NVs to screen for 90 % confidence;
- about 2-8 days at 2-6 h per NV.

**Identification signatures:**
- a DD resonance at the pair's (A_zz, A_perp) with twice the single-nucleus contrast;
- correlation spectroscopy showing two spins at identical frequencies;
- the 13C-13C dipolar coupling (10-100 Hz) in a double-resonance spectrum.

The partner reports the measured A_zz, A_perp and, where possible, dphi before the main run.
A register other than sites 1478 and 1419 needs a frozen, hashed addendum (T2 phases, sign,
predictions) before data (criteria `sign_rule`).

## 3. Field, frequencies, bandwidths, timing

| element | value (site 1478; recompute for the found site) | requirement |
|---|---|---|
| static field | 0.5 T along the NV axis | alignment <= 0.5 degree (tilt 1 degree raises R by ~20 % [N]); stability 1e-5 per hour |
| electron 0 <-> -1 | 11.14 GHz (\|D - gamma_e B\|) | MW Rabi >= 20 MHz (pi = 25 ns) |
| 13C Larmor (m_s = 0) | 5.353 MHz | RF coil, 13C Rabi ~10 kHz (pi/2 = 25 us, pi = 50 us) |
| pair resonance (m_s = -1) | 5.347 MHz (Larmor - A_zz) | resolved by DD spectroscopy |
| one exposure repetition | MW slot 1 us (pi on 0 <-> -1 in the flip protocol; idle in no_flip), laser 1 us at saturation, wait 0.5 us: 2.5 us | flip protocol recommended (4-25x less averaging than no_flip) |
| echo | one global RF pi at the exact time midpoint of every ZQ and SQ exposure, also at n = 0 | n must be even |
| AWG timing | <= 100 ps grid | DD mapping blocks at ~233 ns spacing |

## 4. Sequences

**One shot:**
1. **Charge and spin initialisation:** 532 nm, 3 us.
2. **Pair polarisation:** DD-based polarisation transfer at the pair resonance (PulsePol or
   SWAP), ~200 us. Measure p_n in step SPAM-2.
3. **Preparation:** a global RF pi/2 at phase phi in {0, 90, 180, 270} degrees. It is omitted
   in the RF-off control.
4. **ZQ phase setting** (T2 settings only):
   - Z_L(2 dphi) = two parked-electron DD blocks plus an RF pi (Phase IV construction);
   - the reachable phases are 0, 120 and 240 degrees for site 1478.
5. **Exposure:**
   - n repetitions (section 3), laser on, or blanked with identical timing (laser-off
     control);
   - echo at the midpoint for ZQ and SQ settings.
6. **Mapping** (Phase IV construction, calibrated by the partner):
   - electron pi/2, the conditional DD (CROT) block, electron pi/2;
   - free-precession steps select the ZQ quadratures XX+YY (``zq_x``) or XY-YX (``zq_y``),
     or the SQ correlator;
   - for ZZ, a global RF pi/2 precedes the mapping;
   - **receiver sign:** the phase of the final electron pi/2 is 0 (s = +1) or 180 degrees
     (s = -1).
7. **Optical readout:** 300 ns photon window.

**A run** is one pass over every setting in a fresh random order:
- every (sequence, n, phase, receiver sign, laser, ZQ phase);
- the RF-off control;
- the bright and dark references.

The pre-registered analysis needs at least 20 runs.

## 5. What is measured (frozen grids, from a pilot SQ rate gamma_p)

| family | settings | grid |
|---|---|---|
| SQ (T1, T3) | sq, laser on and off, echo | n = even(x / gamma_p), x in {0, 0.2, 0.4, 0.8, 1.6} |
| ZQ (T1, T3) | zq_x and zq_y, both receiver signs, laser on and off, echo, ZQ phase 0 | the SQ points plus n = even(x / (0.1 gamma_p)), x in {0, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4}; T1 uses n <= even(1.6 / (0.1 gamma_p)) |
| ZZ (T2) | zz, both receiver signs, laser on, no echo, ZQ phases 240 and 0 degrees | n in {0, 20,000} |
| RF-off control | zq_x, both signs, n = 0 | — |
| references | bright (m_s = 0), dark (m_s = -1) | every run |

The pilot SQ scan is not analysed. With the model's own rate (flip, gamma_p = 1.418e-3 per
repetition):
- SQ at n = 0, 142, 282, 564, 1128;
- ZQ additionally at 1410, 2820, 5640, 11280, 22562, 45124 (`docs/experimental_gate0/data/e1_predictions.json`).

**Matched experimental conditions:**
- ZQ and SQ come from the same register, in the same interleaved runs, with the same exposure
  unit, echo, mapping and readout. Only n and the extracted quadrature differ.
- Each rate is fitted where its coherence decays measurably and is not saturated.
- **Why not compare fractional losses at one common exposure.** At n = 20,000 the SQ
  coherence is gone (fractional loss 1). The ratio of fractional losses, 0.227 [N], would
  then fail T1 although the predicted rate ratio is 0.0093. Phase IV's per-block wording
  allowed this misreading; the frozen criteria do not.

## 6. SPAM and charge state

| step | what | used for |
|---|---|---|
| SPAM-1 | bright and dark references in every run | count-to-population conversion, pooled over runs; the per-run values feed the drift gate |
| SPAM-2 | nuclear polarisation p_n by nuclear Rabi with mapped readout | amplitude cross-check (rates do not depend on it) |
| SPAM-3 | mapping contrast on the polarised state | converts ZZ to the ideal scale (reported; T2 thresholds are on the mapped scale, which is conservative) |
| SPAM-4 | NV- fraction (optional charge readout) | report; charge dynamics scale contrast, and rates and ratios are contrast-free |

## 7. Pre-registered tests, gates and predictions (`e1_criteria_v1.json`)

| test | pass | fail | prediction [N] (flip) |
|---|---|---|---|
| T1 protection | R + 3 sigma <= 0.1 | R - 3 sigma > 0.1, or a robust profile lower bound > 0.1 | R = 0.0093 |
| T2 interference | s dZZ - 3 sigma >= 0.08 | s dZZ + 3 sigma < 0.03 | +0.160 (mapped) |
| T3 model | R_full in [0.003, 0.035] and the ZQ rate in [5e-6, 2.5e-5] per repetition | the 3-sigma interval of either lies wholly outside | R_full = 0.0086; 1.21e-5 per repetition |

Anything else is INCONCLUSIVE.

**Validity gates.** A failed gate makes the dependent tests INCONCLUSIVE. It never turns into
a pass.

| gate | what it checks |
|---|---|
| G1 | RF-off signal below 5 % of the ZQ amplitude, resolved to 5 % at 3 sigma |
| G2 | receiver alternation complete (the background is reported) |
| G3 | laser-off data present |
| G4 | dynamic range: SQ gamma n_max in [0.8, 3.2]; the ZQ grid reaches x = 1 at the threshold rate |
| G5 | the fitted SQ signal at the last point is >= 3 sigma |
| G6 | drift: reference change <= 10 % or within noise; half-split rates agree within 3 sigma |
| G7 | chi2 p >= 0.001 for every fit |
| G8 | pooled reference contrast >= 10 sigma |

**What the model does not predict:** laser-off rates (no intrinsic nuclear decay is modelled)
and absolute amplitudes.

## 8. Shots, power and time

`python -m e1_analysis power`, flip protocol, P(PASS) >= 0.9 under the prediction. One
register, 20 runs, averaging only (screening and set-up excluded):

| readout | T1 | T3 | T2 |
|---|---|---|---|
| averaged, 0.03 photons per shot, contrast 0.3 | 16 h | 84 h | 204 h |
| with a solid immersion lens, 0.1 photons per shot | 4.7 h | 25 h | 61 h |
| repetitive single-shot 14N readout, F = 0.9, 120 ms [A: needs a demonstrated room-temperature capability] | 2.5 h | 2.7 h | 2.2 h |

T1 and T3 share their data.

**Reading:**
- T1, the decisive test, is hours.
- With averaged readout, T2 is the expensive test; a solid immersion lens or single-shot
  nuclear readout is strongly preferred.
- T2 is sized to PASS. Showing a FAIL (no interference) needs about 4x more ZZ shots.

## 9. Raw data and analysis

**Data format.** Schema `e1-raw-1` (`src/e1_analysis/schema.py`):
- `manifest.json`: register, timing, frozen grids, criteria hash;
- `records.csv`: one row per (run, setting), with shots and photon counts.
- Raw time-tagged photons are archived by the partner and listed in the manifest. The
  analysis needs only the aggregated counts.

**Analysis:** `python -m e1_analysis analyze DATASET --json report.json --markdown report.md`.

**Rehearsal.** The partner can rehearse with `python -m e1_analysis simulate --scenario
{protected, unprotected, background, spurious, intrinsic}`. The outcomes of those scenarios are
in the package tests: false protection never passes.

## 10. What the partner must supply (before the main run)

- measured n0, contrast, MW and RF Rabi frequencies, field stability and alignment
  procedure;
- the found register's A_zz, A_perp and dphi, with the identification spectra;
- the pilot SQ rate (sets the grids, recorded in the manifest before data);
- confirmation of RF-off, laser-blanking and receiver-phase capability;
- the available measurement hours, data-ownership terms and a priced quotation.

## 11. Cost and schedule (planning estimate, not a quote)

- **EUR 10-30k:** 2-6 weeks of a room-temperature NV set-up, sample and consumables;
- **schedule:** about 2-8 days of screening plus 1-9 days of averaging, depending on the
  readout.

Quotations are required (`e1_rfq.md`). Nothing here is scheduled or contracted.
