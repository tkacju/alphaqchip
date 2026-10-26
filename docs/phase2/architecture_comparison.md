# Architecture comparison (Phase II, Tasks 3 and 4)

Date: 2026-10-12. Branch `phase2-discovery`.

**Data:**
- `docs/phase2/data/candidates_ab.json`, `candidates_ab_grid.json` (A and B);
- `candidate_c.json` (C);
- `archsearch.json` (Task 4);
- `qec_metrics.json` (the metrics, defined in `qec_validation.md`).

**Tags:** [M] measured, [C] computed, [A] assumption, [H] hypothesis, [W] what-if (an
unmeasured capability, labelled wherever it is used).

## 0. Summary

| | A: SiC PL6 register, 295 K | B: NV-13C register, 300 K | C: N@C60 island, 5 K |
|---|---|---|---|
| physical basis | demonstrated RT e-n entanglement and a 0.24-0.30 ms nuclear memory [M] | demonstrated RT single-shot nuclear readout (Dréau 2013: 96 % in 120 ms) and a > 1 s illuminated 13C memory (Maurer 2012) [M] | ensemble N@C60 physics [M]; no single molecule operated as a qubit [H] |
| best logical error per round | saturated with strongly coupled data (back-action proxy); 0.98 % per 2.76 ms with weak data [W x6] | 0.33 % per 2.76 ms (phase-flip-3) [W x3]; 2.5 % per 5.83 ms ([[5,1,3]]) | 1.4e-3 per 323 us at d = 7 [H x10] |
| matched physical memory | 0.068 % per 2.76 ms (illuminated 13C) | 0.068 % / 0.14 % | 2.3e-3 per 323 us (one shelved 15N, same hypotheses) |
| suppression ratio Lambda | undefined (single distance) | undefined (single distance) | ≈ 2.1 (5→7 and 7→9), conditional |
| break-even | no (margin 0.07) | no (margin 0.21; 0.06 for [[5,1,3]]) | model-internal only, at d = 7 (marginal after the trajectory correction) |
| verdict | not a QEC candidate today; a memory and entanglement milestone | best room-temperature candidate; break-even in the model only with readout back-action on the data reduced >= 10x plus three other what-ifs | best Lambda in the program, falsifiable, conditional on an LRU that does not exist |

**No room-temperature architecture reaches break-even** against the best demonstrated
room-temperature memory with today's physics in any model here. The scan of `backaction_whatif.json`
locates the binding term: readout back-action on the stored data (§2).

## 1. Candidate A: the SiC PL6 three-spin register (295 K)

**What is specified** (`sic_benchmarks.md`):
- **Hamiltonian:** D, B and the A_zz of the two 29Si [M]; A_perp unknown.
- **Initialisation:** optical pumping of the electron; DNP of a first-shell 13C to 0.98 [M].
- **Control:** MW + RF gates; a nuclear CNOT via electron controlled phase; a strong-coupling
  SWAP [M].
- **Storage:** 244-296 us in the n1-n2 pair, reproduced by the slow-jump model with
  r ≈ 0.6-1.2 [C, r fitted].
- **Thermal relaxation:** T1 = 146-188 us [M, other centres].
- **Readout:** averaged only [M absence].

**Capabilities a PL6 QEC demonstrator needs**, all unmeasured:
1. Single-shot readout at 295 K, of the electron (spin-to-charge or resonant schemes are
   cryogenic today) or of a readout nucleus (repetitive QND, as for the NV).
2. Data storage that survives the readout. The demonstrated registers are strongly coupled
   (6-13 MHz). An optical cycle that repumps the electron through the metastable state at a
   random time imprints a random phase of order 2 pi x 10 MHz x 100 ns on such data (no-go
   audit item 1, filter F1). Weakly coupled (≲ 50 kHz) data nuclei near PL6 have not been
   characterised at 295 K.
3. T1 well above the readout window. With T1 = 149 us, every millisecond of readout costs
   about 7 jumps of the electron.

**Simulations** (the same validated sampler as PR #12, `alphaqchip.qec.nv_rt_register`):

| design | result |
|---|---|
| strongly coupled data, zero back-action (PR #12's choice, labelled conditional and unphysical) | 1.8-2.8e-4 per 12 us round with a single-shot 6 us readout [W]; would beat the 244 us memory 137x |
| the same, NV optical-cycle back-action as a labelled proxy | saturated at 1, 30 and 300 readout repetitions |
| weakly coupled data (20 kHz), proxy back-action, 100x collection, improved initialisation, +1 decoupling | 0.98 % per 2.76 ms (phase-flip-3), 12 % per 5.83 ms ([[5,1,3]]) vs 0.068 % / 0.14 %: margin 0.069 / 0.012 |

**Verdict.** The PL6 register fails as a room-temperature QEC register on readout back-action
plus T1. The zero-back-action row shows how much the verdict depends on a single unmeasured
quantity: PL6's own optical-cycle dynamics. Measuring it (milestone S2 in
`prototype_specifications.md`) would turn the proxy into data.

**Neutral divacancies (PL1-PL4).** Treated separately (`sic_benchmarks.md` §6). There is no
room-temperature single-centre operation in the evidence base, so they are not a 300 K
candidate here.

## 2. Candidate B: NV-13C (300 K), challenging the star register

PR #12 used a star register: an NV with 3 or 5 weakly coupled 13C data and a readout nucleus
(Dréau's 258 kHz 13C, or the nitrogen). Its verdict was a NO-GO at 300 K, closest of the room-temperature options. Each of
the following was challenged without artificial T1 suppression (T1 from the Cambria fit,
gamma/Omega 2.1-2.6).

| challenge | what was varied | finding |
|---|---|---|
| T1 (scan with the other parameters fixed) | 6 ms → 1 s | eps per round 16 % → 15 %: **T1 is not the bottleneck at 300 K; readout back-action is** |
| coupling strength | A = 5, 10, 20, 50 kHz | faster CROTs vs more back-action per readout: best 10-20 kHz with improved initialisation (2.0-2.5 % at 100x) |
| leakage-aware control | p+1 init 0.162 (computed) vs 1e-3 [W]; spin-1 decoupling of +1 sojourns [W] | the largest single gain: 24 % → 2.0 % (20 kHz, 100x); decoupling then 2.1 % → 0.33 % (archsearch) |
| measurement | 1x / 10x / 100x Dréau photon collection [W]: 20,000 / 2,000 / 200 repetitions | 1x saturates at every temperature; 100x is best at the rate-model back-action; 10x suffices once back-action is suppressed (scan below) |
| code | phase-flip-3 (dephasing only) vs [[5,1,3]] | [[5,1,3]] needs ~2x the round time and 4 stabilisers: 2.5 % vs 0.33 % |
| temperature | 300 / 250 / 200 / 137 K | 0.33 / 0.30 / 0.27 / 0.22 %: weak, because back-action dominates |
| spectators | one electron per register; data idle during readout | included in the sampler (readout back-action on idle data) |
| scheduling | readout after each stabiliser; dark-time CROTs at the first DD resonance | fixed |

**Best design (archsearch Pareto front):** NV, 300 K, 20 kHz data, 100x collection [W],
improved initialisation [W], +1 decoupling [W], phase-flip-3:
- 0.33 % per 2.76 ms (upper 95 %: 0.34 %);
- the illuminated 13C memory over the same time: 0.068 %;
- margin 0.207, so **4.8x short of break-even**;
- it beats the dark 13C memory (8.2 ms T2*) and the PR #12 star register.

The phase-flip code is a memory diagnostic, not a logical qubit. With an arbitrary-error code
([[5,1,3]]) the best margin is 0.058 at 300 K (17x short).

**What would be needed for break-even:** the back-action scan below answers it. Beating a
weaker memory is not break-even: 55 designs beat the dark 13C (8.2 ms T2*).

**Back-action scan** (`scripts/phase2_backaction_whatif.py`). The dwell-time variance is
scaled at 300 K with 20 kHz data:

| collection | init / +1 decoupling | back-action variance | phase-flip-3 margin | [[5,1,3]] margin |
|---|---|---|---|---|
| 100x | improved / yes | x2 (Unden 2016 implies) | 0.10 | 0.041 |
| 100x | improved / yes | x1 (rate model) | 0.21 | 0.058 |
| 100x | improved / yes | x0.1 | 0.99 | 0.22 |
| 100x | improved / yes | x0.01 | 6.3 | 1.69 |
| 10x | improved / yes | x1 | 0.11 | 0.078 |
| 10x | improved / yes | x0.1 | **2.35** | 0.53 |
| 10x | improved / yes | x0.01 | 9.3 | **2.03** |
| 10x or 100x | computed / no | x0.01 | <= 0.03 | <= 0.04 |

**Reading:**
- **Readout back-action on the data is the binding term at 300 K.** The electron spends a
  random time in m_s = -1 during each readout repetition.
- With it reduced 10x, the phase-flip memory passes break-even even at 10x collection. With
  it reduced 100x, so does [[5,1,3]].
- Initialisation leakage and +1 sojourns become binding once back-action is suppressed, so
  both what-ifs are needed too.

**Physical routes to the suppression** (`prototype_specifications.md`, P-B):
- protected nuclear pairs (demonstrated cryogenically, Reiserer 2016);
- small-A_zz data nuclei (in conflict with selective addressing).

The decode overhead of the pairs is not modelled, so these rows are upper bounds.

## 3. Candidate C: the N@C60 nuclear-memory island (5 K)

**Reproduction.** PR #13's Stage 3 Stim ratio (2.4-2.7, without leakage tracking) is
reproduced by the Phase II model with an ideal LRU: 2.43 [2.20, 2.70]. PR #13's 3.0 / 3.7 were
threshold proxies, not ratios (no-go audit item 8).

**Added in Phase II:**
- **2D spectators and pulse crosstalk** (exact 32-level dynamics, `alphaqchip.phase2.spectators`):
  - shelving is mandatory;
  - same-class molecules must stay 25 nm apart while either is active;
  - so each gate layer is time-multiplexed into k_sub ≈ 14.6 sub-layers of 2 us, and a round
    takes 323 us.
- **Readout:** the correlated-shot model (0.49 % at baseline; NV ionisation variants).
- **Storage during readout and multiplexing:** electron jumps plus 15N T2n.
- **Leakage:** tracked per qubit, with seepage and a hypothetical LRU.

**Falsification attempts.** One hypothesis at a time, at 24k/16k shots. Intervals are 95 %
from the error counts.

| hypothesis | case | Lambda (5→7) | effect |
|---|---|---|---|
| baseline | plausible values, 50 % LRU | 1.85 [1.5, 2.2] | refined: see below |
| H1 deuterated material, 2H bath | 3x worse / 3x better | 1.15 / 2.41 | **critical** |
| H2 15N T2n | 17 ms / 1 s | 1.76 / 2.24 | moderate |
| H3 electron-nitrogen swap | 3.4e-3 / 4.7e-4 | 1.81 / 2.60 | moderate |
| H4 single-molecule NV readout | ionisation 1e-3 / 1e-2, unheralded | 2.12 / 1.97 | small (CR heralding removes it) |
| H5 shallow-NV T2 | 7 shots, 288 us readout | 1.89 | small |
| H6 spectral classes | 3 / 1 | 2.04 / 1.86 | small |
| H7 slow-bath tracking | 3x | 2.60 | helpful |
| H8 2D crosstalk isolation | R_excl 15 nm / residual ZZ 1e-3 / 4 activations per round | 1.23 / 1.93 / 1.59 | **critical** (the exclusion radius) |
| H9 placement | pitch 3.8 nm | 1.99 | small |
| H10 LRU | none / 10 % / ideal | 1.01 / 1.77 / 2.25 | **decisive** |
| T1 transfer to the device host | 10x shorter | 1.87 | small at 5 K |

**Refined runs** (100k / 64k shots):

| case | Lambda (5→7) | eps_L(7) per round |
|---|---|---|
| baseline, pooled over two independent runs | 2.08 [1.95, 2.22]; 7→9: 2.14 [1.83, 2.51] | 1.4e-3 |
| no LRU | 0.92 [0.91, 0.93] | 0.24 |
| ideal LRU | 2.43 [2.20, 2.70] | 1.1e-3 |
| pessimistic joint (H1, H2, H3, H4, H10 at their weak ends) | 0.96 [0.94, 0.98] | 0.041 |
| best plausible joint (H2, H3, H6, H7, H10 at their strong ends) | 3.10 [2.62, 3.67] | 3.9e-4 |

**Verdict.**
- The island is **not falsified** with the hypotheses at plausible values: Lambda ≈ 2.1 holds
  from d = 5 to 9.
- It **is falsified** (Lambda < 1) without an LRU, or with several hypotheses at their weak
  ends.
- Three hypotheses decide it:
  - H10, a leakage-reduction unit for S = 3/2 molecules (no design exists);
  - H1, the 2H-bath quasi-static noise of the deuterated derivative;
  - H8, crosstalk isolation (a 25 nm same-class exclusion, which costs 15x time-multiplexing).
- The full-manifold trajectory check lowers Lambda further (§4 of `qec_validation.md`).

## 4. Constrained architecture search (Task 4)

Script: `scripts/phase2_archsearch.py`. It was run after the benchmarks, as the directive
requires, and is deliberately small.

**Grammar** (384 designs):

| axis | values |
|---|---|
| spin selection, host, isotopes | NV-13C or PL6-29Si/13C; data coupling 20 kHz (weak) or 2 MHz (strong) |
| thermal environment | 300 / 250 / 200 / 137 K (NV T1 from the Cambria fit; PL6 T1 known only at 295 K) |
| measurement | repetitive QND readout through a readout nucleus: 1x / 10x / 100x collection (20,000 / 2,000 / 200 repetitions, 1 / 2 / 3 % error) [W except 1x repetitions] |
| initialisation | computed optical pumping (p+1 = 0.162) or improved (1e-3) [W] |
| control and scheduling | standard 0 <-> -1 CROTs, or spin-1 decoupling of +1 sojourns [W] |
| code | phase-flip-3 or [[5,1,3]] |
| topology and ancilla allocation | star register: one electron ancilla, n data nuclei (the only topology whose interfaces are fully specified for A and B) |
| spectral addressing and crosstalk | weak-coupling selectivity via DD resonances; the island's spectral classes and exclusion radius are explored in the C variations (H6, H8) |

**Filters**, applied before any simulation, each with its evidence:

| filter | rule | evidence | rejected |
|---|---|---|---|
| F1 | strongly coupled data + optical readout of the same electron | random repump time → random phase (no-go audit §1; PL6 proxy rows saturate) | 192 |
| F2 | PL6 below 295 K | T1(T) of PL6 unmeasured (no data, not a physics claim) | 144 (overlapping) |
| F3 | 1x collection at >= 250 K, weak coupling | the grid rows saturate | 32 |
| F4 | heterogeneous designs without physically specified interfaces | only the island's NV readout is specified (candidate C) | (by construction) |

**Result:**
- 288 designs rejected, 96 evaluated, **0 at break-even** against the illuminated memory, and
  55 beating the dark 13C memory.
- **Pareto front** (margin up, temperature up, unmeasured count down): six NV phase-flip
  designs, from 300 K with one what-if (margin 0.021) to 137 K with four (margin 0.316).
- **Every survivor lists its unmeasured capabilities** in `archsearch.json`. Example, the best
  300 K design: 100x collection, initialisation leakage <= 1e-3, spin-1 decoupling of +1
  sojourns.

**What the search does not show.** It does not show that room-temperature QEC is impossible.
It shows that, within this grammar, with the measured parameters and the labelled what-ifs, no
design beats the best demonstrated room-temperature memory. Outside the grammar, untested:
- photonic links between registers (needed for any distance family);
- different readout physics (photoelectric, spin-to-charge at room temperature);
- isotope-engineered hosts with designed nuclear positions;
- other colour centres (e.g. group-IV in diamond, which is cryogenic).

## 5. Ranking

1. **For a logical-qubit claim at all:** C, at 5 K. It is the only architecture with a distance
   family and Lambda > 1, but it rests on ten hypotheses and needs an LRU invention.
2. **For room temperature:** B (NV-13C). It is the best modelled. Break-even needs readout
   back-action on the data reduced >= 10x (protected pairs), plus heralded initialisation,
   +1 decoupling and 10x collection. The cheapest decisive test is the back-action calibration
   BX1.
3. **For a room-temperature memory and entanglement milestone:** A (PL6). It has the
   demonstrated physics, but no QEC path until single-shot room-temperature readout and a
   back-action measurement exist.
