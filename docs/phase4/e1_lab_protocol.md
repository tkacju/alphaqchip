# E1 lab protocol: a protected 13C-pair memory under repeated NV readout at room temperature

> **Status note (Experimental Gate 0, 2026-10-13).** The measurement design here is superseded by `docs/experimental_gate0/e1_partner_protocol.md`. Changes: rates per repetition on grids matched to each coherence's dynamic range (the per-block, matched-exposure reading saturates); a required laser-off control; receiver alternation; an RF-off control; frozen criteria with a hash; one continuous channel per exposure in the predictions (the flip SQ rate was 8.6 % low with 200-repetition blocks). The register yield and the physics predictions stand. The original text below is kept.

Date: 2026-10-13. **Status:** ready for a partner laboratory. Every prediction below is
pre-registered: it is written down here before any data exist.

**Code:** `alphaqchip.phase4.e1_sequence`. **Script:** `scripts/phase4_e1.py`.

**Data:** `docs/phase4/data/e1.json` (signals, systematics, statistics, yield).

**Tags:** [V] measured, [D] derived, [N] numerical (this phase), [A] assumption, [—] missing.

## 1. Research question and what E1 can and cannot decide

**Question.** Does a symmetric (C3v) pair of 13C nuclei keep its zero-quantum (ZQ) coherence
through repeated optical readout of its NV, at a rate far below a single 13C in the same
register? Is the residual leakage state-dependent, as the interference model predicts?

**E1 decides:**
- whether the readout-back-action model (the basis of every room-temperature number in
  Phases II-IV) is right;
- whether the "protected memory" exists.

**E1 cannot reopen room-temperature QEC.** That is excluded by the gate T1 floor for any
control (`alternative_nv_control.md` §4). The phase-flip code also loses at 77 K with correct
gates (`independent_qec_validation.md` §3). E1 is a physics and model-validation experiment,
not a step toward a room-temperature processor.

## 2. Register: what to find, and how many NVs to screen

**Target.** One NV in natural-abundance (1.1 % 13C) electronic-grade diamond, with one C3v
pair:
- |A_zz| 5-10 kHz and A_perp 5-12 kHz (the E1 window);
- model sites: orbit 1478 (6.0 / 10.9 kHz, dphi = -120 degrees, dark ZQ phase 60 degrees) and
  orbit 1419 (7.2 / 5.0 kHz).

**Yield audit [N, `e1.json` "yield"]:**

| assumption tested | fraction of NVs with >= 1 pair in the E1 window |
|---|---|
| point dipole (baseline) | 9.9 % |
| per-orbit model error 15 % / 30 % (symmetry preserved), 8 draws each | 9.7-12.6 % / 8.1-10.7 % |
| plus random contact terms (20 kHz scale, r0 = 0.35 nm) [A] | 7.3-11.6 % |
| per-site symmetry breaking (strain-like) 0.1 % / 1 % / 3 % of A, against a 300 Hz protection tolerance | 10.7 % / 10.6 % / 7.3 % |
| 13C abundance 0.1 % / 0.5 % / 2 % | 0.075 % / 2.2 % / 28 % |
| broad window (4-15 kHz each) | 22 % |
| any usable pair (3-60 kHz) | 44 % |

**Readings:**
- **The yield is robust to hyperfine-model errors**, because errors move orbits in and out of
  the window roughly evenly. It is also robust to plausible strain: realistic strain gives
  10^-4-10^-3 relative symmetry breaking, i.e. ~1 Hz.
- **It depends on 13C abundance:** an isotopically purified sample has essentially none.
- **Yield range used for planning: 7.3-12.6 %.**

**Screening effort:**
- 17-30 NVs for a 90 % chance of at least one E1-window register; 9 NVs for the broad window;
- at 2-6 h per NV of room-temperature DD spectroscopy: **2-8 days of screening.**

**Identification signatures:**
- a DD resonance at the pair's (A_zz, A_perp) with twice the single-nucleus contrast;
- correlation spectroscopy showing two spins at identical frequencies;
- the 13C-13C dipolar coupling (~10-100 Hz) in a double-resonance spectrum.

**Do not assume the partner already has the pair.**

## 3. Sequence (0.5 T along the NV axis, alignment <= 0.5 degree, room temperature)

### 3.1 Frequencies and pulses (site 1478; recompute for the found site)

| element | value | how |
|---|---|---|
| electron 0 <-> -1 | 11.14 GHz (D - gamma_e B) | MW, Rabi >= 20 MHz (pi = 25 ns) |
| 13C Larmor (m_s = 0) | 5.354 MHz | RF coil, Rabi ~ 10 kHz (pi/2 = 25 us) |
| pair resonance in m_s = -1 | 5.354 MHz - A_zz = 5.348 MHz | — |
| CROT (Phase III design) | tau = 233.3 ns, N = 607 units (XY8), 566 us | AWG grid <= 100 ps |
| DD-only CNOT (this phase) | block with the electron parked, wait (calibrated, <= 187 ns), pi/2, block: 1133 us | Task 2 |
| exposure block | 200 x (MW pi on 0 <-> -1 [protocol "flip"] or none [protocol "no_flip"], laser 1 us at saturation, wait 0.5 us) = 0.5 ms | fix one protocol per data set |

### 3.2 One shot

1. **Charge and spin initialisation:** 532 nm, 3 us.
2. **Pair polarisation:** 20 repetitions of a DD-based polarisation transfer (PulsePol or
   SWAP) at the pair resonance, ~200 us. Expected nuclear polarisation p_n ~ 0.8 [A],
   calibrated in step 6.
3. **Preparation:** a global RF pi/2 at phase phi in {0, 90, 180, 270} degrees (electron in
   0: both members identical). This creates ZQ, SQ and DQ coherences.
4. **Optional ZQ phase setting:** Z_L(2 dphi) = [two parked-electron DD blocks] + [RF pi],
   ~1.2 ms. For site 1478 this sets the ZQ phase to 0, 120 or 240 degrees.
5. **Exposure:** M blocks.
6. **Mapping:** a phase-stepped correlator readout. Electron pi/2, the CROT block, electron
   pi/2. This maps (n_a . sigma_a)(n_b . sigma_b) onto the electron. Free-precession steps
   rotate the nuclear frame and select XX + YY (ZQ-type) or XX - YY (DQ-type). A global RF
   pi/2 before the mapping gives Z_a Z_b.
7. **Optical readout:** 300 ns photon window.

### 3.3 Filtering without post-selection

- **ZQ signal:** the mean of the XX + YY correlator over the four preparation phases (DQ and
  SQ cancel, checked [N]).
- **SQ reference:** the same nuclei, with the weights cos(phi) and sin(phi) on the
  single-nucleus correlator.
- **Leakage:** <Z_a Z_b> (code-space population P_code = (1 - <ZZ>) / 2).
- **No heralding, no conditioning on outcomes.** The charge state enters every signal as the
  same contrast factor and cancels in ratios.

## 4. Pre-registered predictions (site 1478, 0.5 T, excitation 5e7 /s, p_n = 0.8)

| quantity | protocol "flip" | protocol "no_flip" |
|---|---|---|
| ZQ decay per block, ZQ phase 0 / 120 / 240 degrees | 2.5e-3 / 3.0e-3 / 2.5e-3 | 2.1e-3 / 2.6e-3 / 2.2e-3 |
| SQ decay per block | 0.274 | 0.074 |
| ratio ZQ / SQ | **0.009-0.011** | **0.029-0.035** |
| <Z_a Z_b> after 100 blocks, phase 0 / 120 / 240 degrees | -0.059 / -0.057 / **+0.116** | -0.053 / -0.051 / +0.104 |
| <Z_a Z_b> after 400 blocks | -0.100 / -0.056 / +0.156 | -0.098 / -0.054 / +0.152 |
| ZQ signal after 100 blocks / at M = 0 | 0.78 | 0.81 |

**Systematics [N]:**
- tilt 0.5 degree -> ratio 0.0105, 1 degree -> 0.0127 (protocol "flip");
- excitation 2.5e7 / 1e8 per s -> ratio 0.0046 / 0.0145;
- a field drift moves SQ phases (echo needed) but not the ZQ phase (common Larmor).

**Model inputs that move these numbers (the Phase III budget):**
- the NV0 hyperfine of distant 13C [A] (factor 0.4-1.7 on the pair error);
- the NV0 spin-flip rate [A];
- the excitation rate (calibrate on the Maurer 10 mW point).

**68 % range of the ratio:** 0.003-0.035 over both protocols, all ZQ phases and the budget.

## 5. Three thresholds, kept distinct

| test | criterion | predicted | refutes |
|---|---|---|---|
| T1: protected-memory demonstration | ZQ decay per block <= 0.1 x SQ decay per block, at 3 sigma, in one protocol | 0.009-0.035 | the protection claim, if > 0.1 |
| T2: interference (dark/bright) signature | <ZZ>(M = 100, 240 deg) - <ZZ>(M = 100, 0 deg) >= +0.08, at 3 sigma; the sign is fixed by dphi | +0.175 | the A_perp interference model, if < 0.03 or of the opposite sign |
| T3: model validation | the ratio lies in 0.003-0.035 and the per-block ZQ decay in 1e-3 to 5e-3 | central values above | the readout model used for every room-temperature number, if outside |

## 6. Statistics, SPAM and drift

**Shot noise** (room-temperature averaged readout: contrast 0.30, mapping 0.9 [A]):
- n0 = 0.03 photons per shot: 79,000 shots per phase point to separate the predicted ZQ
  signal after 100 blocks (0.78) from the T1 threshold model (0.065) at 3 sigma;
- that is **4.5 h per setting** (4 phases, 100 blocks per shot);
- **1.4 h with a solid immersion lens** (n0 = 0.1).

**Minimal programme:**
- ZQ at M = 0, 100, 400 for phases 0 and 240 degrees;
- SQ at M = 0, 2, 5;
- one exposure protocol;
- **2-3 days of averaging** (about 1 day with a solid immersion lens), after 2-8 days of
  screening.

**SPAM:**
- M = 0 points normalise every curve.
- p_n is measured by nuclear Rabi with readout.
- The mapping contrast is measured on the polarised state.
- Charge-state contrast cancels in ratios.

**Drift:** interleave the M values and phases within each run (no long blocks of one
setting); log the field (Larmor frequency) every hour; re-centre the RF.

**Misalignment:** measure the tilt from the 13C Larmor frequency in m_s = 0 and -1; reject
data above 1 degree.

**Measurement-induced decay during tomography:** the mapping and readout come once at the end
of each shot. Their cost (one CROT, one optical readout) is identical for all M and cancels in
the decay rates.

## 7. Equipment, partner, cost

| item | requirement |
|---|---|
| setup | room-temperature confocal NV microscope with photon counting; solid immersion lens recommended |
| field | 0.5 T permanent magnet, aligned <= 0.5 degree, stable to 1e-5 per hour |
| MW / RF | 11.1 GHz amplifier for >= 20 MHz Rabi; RF coil at 5.35 MHz, ~10 kHz 13C Rabi |
| AWG | <= 100 ps timing grid (DD at 233 ns) |
| sample | natural-abundance electronic-grade CVD diamond (2 % 13C would raise the yield to 28 %) |
| partner | a group with demonstrated room-temperature DD control of 13C (correlation spectroscopy and nuclear polarisation) |
| cost | EUR 10-30k estimate (2-6 weeks of setup time, sample, consumables), **subject to partner quotes** |
