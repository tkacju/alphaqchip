# Prototype specifications (Phase II, Task 6)

Date: 2026-10-12. Branch `phase2-discovery`.

**What this document specifies** (every one is falsifiable, each with the experiment that
would invalidate it):
1. the best 300 K candidate, P-B (NV-13C);
2. its fallback, P-A (the SiC PL6 room-temperature memory milestone);
3. the 5-10 K candidate, P-C (the N@C60 island);
4. the reassessment of the molecular experiments M1 and M4a.

**Tags:** [M] measured, [C] computed, [A] assumption, [H] hypothesis, [W] what-if. Costs are
planning estimates (partner-lab access assumed), not quotes.

## P-B: NV-13C room-temperature register (best 300 K candidate)

### Configuration

```
        13C d1      13C d2      13C d3        data: weakly coupled 13C, |A_zz| ~ 20 kHz,
           \           |           /            A_perp ~ 20 kHz, distinct A_zz for addressing
            \          |          /
              [ NV-  electron S=1 ]          ancilla: NV electron, qubit {0, -1}
                       |
       [ readout nucleus: 13C, A_zz 258 kHz ]   repetitive QND readout (Dréau 2013); or the
       [ (or the nitrogen at higher field)  ]   nitrogen (83 % at 0.53 T, Dréau 2013)
                       |
              optics: 532 nm readout, photonic collection (10x-100x Dréau) [W]
```

**Host:** natural-abundance or lightly enriched bulk diamond. Single NV from N implantation
and annealing.

**Field** along the NV axis:
- 0.16 T for the measured 96 % readout of a 258 kHz 13C (`nv.readout.13C.dreau`) [M];
- 0.53 T for the nitrogen (83 %, limited by its relaxation; `nv.readout.14N_13C.dreau`) [M].

**Hamiltonian** (lab frame, secular in the electron):

H = D S_z^2 + gamma_e B S_z + A_N S_z I_z^N - gamma_N B I_z^N + sum_k [A_zz,k S_z I_z,k + A_perp,k S_z I_x,k - gamma_C B I_z,k]

| term | value | provenance |
|---|---|---|
| D | 2.87 GHz | [M] |
| T1 (300 / 250 K) | 5.36 / 10.9 ms; gamma/Omega 2.1-2.6 | [M] Cambria 2023 fit (`nv_relaxation`) |
| data couplings | 20 kHz (design choice); sites from DD spectroscopy | [A] (Taminiau 2012; Bradley 2019 registers [M]) |
| CROT | first DD resonance, T = (pi/4) / A_perp = 39 us | [C] ideal-selectivity bound (PR #12) |
| readout | repetitive QND of a 258 kHz 13C at 0.16 T: 96 % in 120 ms (20,000 x 6 us) | [M] Dréau 2013 |
| readout what-ifs | 10x / 100x collection: 2,000 / 200 repetitions, 2 / 3 % error | [W] |
| initialisation | computed optical pumping p+1 = 0.162; improved 1e-3 (heralded through the readout nucleus) | [C] / [W] |
| readout back-action | rms dwell in m_s = -1 of 1.13 us per 200-repetition readout | [C] rate model; at most half of Unden 2016's measured decoherence |

### Schedule (one phase-flip round)

Per stabiliser (two per round):
1. optical initialisation (3 us; heralded variant [W]);
2. two CROTs at the first DD resonance (2 x 39 us);
3. map to the readout nucleus (2 x 50 us);
4. repetitive readout: 200 repetitions x 6 us at 100x [W], or 2,000 at 10x [W].

The round takes 2.76 ms (100x) or 24.4 ms (10x).

### Predicted observables

`archsearch.json`, `backaction_whatif.json`; 95 % upper bounds from 60k test shots.

| design | eps per round | illuminated 13C, same time | margin |
|---|---|---|---|
| demonstrated readout (1x) | saturated (0.5) | | 0 |
| 100x, improved init, +1 decoupling (rate-model back-action) | 0.33 % (0.34 %) | 0.068 % | 0.21 |
| the same, back-action as Unden 2016 implies (x2) | 0.67 % | 0.068 % | 0.10 |
| the same, back-action variance x0.1 [W] | 0.069 % (0.075 %) | 0.068 % | 0.99 |
| **10x**, improved init, +1 decoupling, back-action x0.1 [W] | **0.26 % (0.26 %)** | 0.60 % | **2.35** |
| 10x, the same, back-action x0.01 [W] | 0.064 % | 0.60 % | 9.3 |
| **[[5,1,3]]**, 10x, improved, decoupled, back-action x0.01 [W] | **0.59 % (0.61 %)** | 1.2 % | **2.03** |
| any collection, without improved init and +1 decoupling, back-action x0.01 | 23-31 % | | < 0.03 |

**Findings:**
- **At 300 K the binding term is readout back-action on the stored data:** the random time the
  electron spends in m_s = -1 during each readout repetition.
- **T1 is not binding.** The T1 scan gives 16 % → 15 % from 6 ms to 1 s, and 250 K gains
  about 10 %.
- **Break-even in the model needs four capabilities at once:**
  1. back-action variance on the data reduced >= 10x (phase-flip) or ~100x ([[5,1,3]]);
  2. initialisation leakage into +1 <= 1e-3;
  3. spin-1 decoupling of +1 sojourns;
  4. about 10x collection. At 100x the round is shorter and the matched-time memory stronger,
     so the same 0.1x back-action gives a margin of only 0.99.

  None is demonstrated at room temperature in this configuration.

### Routes to back-action suppression (physically specified, not yet modelled with their overheads)

1. **Protected nuclear pairs.** Store each data qubit in {\|01>, \|10>} of two 13C with A_zz
   values within dA. The common random phase cancels and the variance scales as (dA/A)^2, so
   dA/A <= 0.3 gives 10x.
   - Demonstrated against the electron's random phase in a cryogenic NV network memory
     (Reiserer et al., PRX 6, 021040 (2016)) [M, 4 K].
   - Cost: two nuclei per data qubit, and a decode and re-encode around every gate. The extra
     dark time raises the 0 <-> -1 jump exposure: about 6 % per millisecond at 300 K.
2. **Data nuclei with small |A_zz| and large A_perp** (near the dipolar magic angle).
   - Back-action scales with A_zz^2 while the CROT rate scales with A_perp.
   - Conflict: selective addressing needs distinct A_zz, and the ideal-selectivity model
     cannot price that, so no simulation is claimed.
3. **A readout that does not park the electron in m_s = -1 conditionally on the syndrome**
   (e.g. charge-state-based readout). There is no specified scheme at room temperature [H].

### Control and interfaces

- MW (2.87 GHz ± γB) and RF (13C and nitrogen) delivery through a coplanar waveguide;
- 532 nm excitation with photon counting and a photonic structure for collection;
- an FPGA sequencer for real-time readout-repetition counting and heralding.

No interface leaves the single-NV register (one distance only).

### Fabrication and experiment requirements

- Electronic-grade diamond; 15N implantation and annealing; screening for an NV with >= 3
  addressable ~20 kHz 13C and a readout 13C.
- Pairs within dA/A <= 0.3 should be common enough to screen for [A]. Exact symmetric-site
  pairs are rare at 1.1 % 13C.
- A photonic collection structure (SIL, nanopillar or grating): 10x Dréau is the requirement
  [W].

### Unresolved assumptions

The four capabilities above, plus:
- the decode overhead of route 1;
- the ideal-selectivity CROT bound;
- the back-action rate model, which is calibrated only to within about 2x.

### Minimum invalidating experiment (BX1): the cheapest discriminating experiment for 300 K

**Setup:** an existing room-temperature NV-13C register (0.16-0.5 T). Interleave N blocks of
readout-nucleus QND readout (CNOT plus 200 optical repetitions) with a data-13C Hahn echo, and
measure the data coherence C(N). Repeat on a 13C pair encoded in {\|01>, \|10>}.

**Prediction for one 13C with A_zz = 20 kHz** [C]:
- C(N) = exp(-0.0100 N), so 1/e at N ≈ 100 blocks;
- with the Unden-2016-implied scale, 1/e at N ≈ 50.

The decay constant scales as A_zz^2. For the pair, A_zz is replaced by dA.

**Decision:**
- single-13C decay within 2x of the prediction **and** pair suppression >= 10x: the 300 K path
  stays open, and the next step is the initialisation and decoupling what-ifs;
- suppression < 10x: NV room-temperature QEC in the star-register class is closed.

**Cost:** weeks of setup time on an existing platform (about EUR 10-30k if contracted).

### Evidence needed before a logical-qubit claim

`qec_validation.md` §6. In particular:
- a measured matched memory (the illuminated 13C at the same field and time);
- a code that corrects arbitrary single-qubit errors;
- a distance family, which a single NV cannot provide.

## P-A (fallback): SiC PL6 room-temperature memory milestone

This builds on what Ren 2026 demonstrated at 295 K:
- e-29Si entanglement (0.945);
- a SWAP into a 29Si-29Si memory (0.925; 244 us vs 1.06 us);
- a > 10 % yield of two-nucleus registers.

**Configuration:** the existing shallow PL6 with n1 (SiIIb, 9.6 MHz) and n2 (SiIIa, 12.5 MHz)
at 33 mT along c (`configs/phase2/sic_pl6_register.yaml`).

**Hamiltonian:** `sic_benchmarks.md` §2. A_perp and this centre's T1 are in the unretrieved
Supplemental Material.

**Milestones, in order of cost:**

| step | experiment | prediction [C] | decision |
|---|---|---|---|
| S1 | store the n1-n2 Bell state with the electron parked in m_s = 0 instead of -1; measure this centre's T1 | tau(0) = 1.5 T1 for any r; tau(-1) / tau(0) = 2 / (1 + r) = 0.9-1.25 with the fitted r | fixes r to about ±0.2 and validates or refutes the slow-jump model on PL6 |
| S2 | apply k readout-like laser pulses during storage; measure the stored coherence vs k | with the NV proxy (80 ns rms dwell per repetition), (A1 - A2) = 2.9 MHz gives about 0.35 coherence per repetition | **the first measurement of PL6's optical-cycle back-action**: the quantity behind filter F1 and the whole candidate-A verdict |
| S3 | in the 200-centre survey, find pairs with dA/A <= 0.3 (symmetry-equivalent sites give dA ≈ 0 for B ∥ c); repeat S2 | back-action variance scaled by (dA/A)^2 | whether a protected pair can survive readout in PL6 |
| S4 | single-shot room-temperature readout of a 29Si by repetitive QND through the PL6 electron | unknown: needs the nuclear T1 under illumination and the photon budget | a first room-temperature single-shot readout in SiC |

**Minimum invalidating experiment: S2.**
- **If** one optical cycle scrambles the stored state, and S3 finds no protected pair, PL6
  registers cannot hold data through readout, and candidate A closes.
- **If** S2 shows weak back-action, candidate A reopens with the strongly coupled (fast-gate)
  registers.

**Cost:** S1-S2 take days to weeks on the existing setup; S3 takes about 1-2 months (survey
data exist).

**Fabrication:** none new for S1-S3 (existing samples). A device would add photonic collection
and isotope control.

**Evidence needed before a QEC claim:** S4, plus a stabiliser measurement with the data held
through readout.

## P-C: N@C60 nuclear-memory island (best 5-10 K candidate)

**Configuration** (PR #13 Stage 3, kept):
- deuterated N@C60-derivative molecules on a 4.3 nm lattice;
- two spectral classes;
- data stored in the 15N, with the electron shelved in \|3/2> while parked;
- shallow-NV readout of each ancilla molecule by DEER with majority voting;
- time multiplexing of 14.6 sub-layers per gate layer (25 nm same-class exclusion);
- a 323 us round at 5 K and 0.34 T.

**Hamiltonian** (per molecule): H = D' S_z^2 + gamma_e B S_z + A S_z I_z - gamma_n B I_z.
- D' = 17.17 MHz [C, the derivative];
- A(15N) = 22.25 MHz [C prediction; M for N@C60];
- plus the dipolar J(r) [C].

**Schedule:** `architecture_comparison.md` §3.

**Predicted observables** (`qec_validation.md` §2-3):
- Lambda 5→7 = 2.08 [1.95, 2.22] and 7→9 = 2.14 [1.83, 2.51];
- eps_L(9) = 6.9e-4 per round;
- 1.73 [1.60, 1.86] after the trajectory correction.

All of these are conditional on H1-H10.

**Fabrication feasibility: not feasible with demonstrated techniques.** It needs:
- deterministic placement of molecules at 4.3 nm with orientation control (M2);
- a shallow NV under each ancilla;
- a leakage-reduction or erasure mechanism (H10) that does not exist.

The first steps are ensemble measurements and one molecule with one NV.

**Minimum invalidating experiments:**
- **M4a**: T2n of the 15N (or 14N) at 5 K, with the electron in \|3/2> vs \|1/2>.
- **The H10 design study.** Below.

### Reassessment of M1 and M4a after the audit (the EUR 40-80k plan)

| | PR #13 | after Phase II |
|---|---|---|
| M4a "go" | T2n >= 17 ms (the Lambda = 2 minimum) | T2n >= ~0.1 s: at 17 ms the full model gives Lambda 1.76, because multiplexing lengthens the round to 323 us |
| M4a physics bound | "T2n <= T1e (0.34 s) by physics" | T2n <= 1/Gamma_exit: 97 ms in \|1/2>, 227 ms in \|3/2>. **Add:** measure T2n in both levels; the slow-jump model predicts the ratio 2.33 |
| M1 | coherence chemistry at 295 / 250 K | **add the 5 K deuterated quasi-static rms (H1)**: a 3x worse bath drops Lambda to 1.15 |
| **new: H10 LRU design study** | not in the plan | **must precede M4b.** Lambda < 1 without an LRU, and none exists for S = 3/2 molecules (no optical pumping). Options to model: leakage-to-erasure conversion by a satellite-line DEER check from the readout NV; NV-assisted polarisation transfer. A desk study of about 1-2 months, low cost |
| **new: H8 isolation** | 2D crosstalk not simulated | a 25 nm same-class exclusion costs 15x multiplexing; 15 nm gives Lambda 1.23. Three spectral classes help (2.04) |
| cost | EUR 40-80k, 3 months | M1 (measurements 1-4 plus a 5 K point) and M4a remain EUR 40-80k. They are **necessary but no longer sufficient**: run the H10 study in parallel, before committing to M4b (partner-lab single molecule) |

**Decision rule [Reversible until M4b].** Stop the island if any of the following holds; each
threshold is a computed one-at-a-time case in `candidate_c.json`:
- **M4a** gives T2n < 17 ms (Lambda 1.76 at 17 ms, storage error > 1 % per round);
- **M1 at 5 K** gives a bath >= 3x the CCE prediction (>= 38 kHz rms, or T2_dd <= 0.7 ms),
  which gives Lambda 1.15;
- **the H10 study** finds no LRU or erasure mechanism reaching >= 10 % per round (Lambda 1.77
  at 10 %, 1.06 at 1 %).

Otherwise proceed to M4b.
