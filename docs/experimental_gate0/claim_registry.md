# Claim registry

Generated from `configs/registry/claims.yaml` (version 1, updated 2026-10-18) by `scripts/gate0_claim_registry.py`. Do not edit by hand.

**Status:**
- **valid**: stands as stated;
- **conditional**: stands under the stated hypotheses;
- **refined**: stands, sharpened by a later result;
- **superseded**: replaced by a later result;
- **refuted**: shown false;
- **artefact**: a numerical artefact;
- **open**: a prediction awaiting measurement.

**Kinds:** measurement (literature only; the project has made none), simulation, derivation, assumption, decision.

**Independent check:** none, internal cross-check (a second implementation by the same author), published measurement, external review (none exists yet).

| status | claims |
|---|---|
| artefact | 3 |
| conditional | 14 |
| open | 2 |
| refined | 8 |
| refuted | 1 |
| superseded | 11 |
| valid | 23 |

## Published measurements the project relies on

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| LIT-BROWN2011-T2N | 15N nuclear coherence time in dilute 15N@C60, read through the electron (inner m_S = +-1/2 manifold), monoexponential decay of the echo vs storage time 2 tau_n | 135 +- 13 ms at 10 K; ~130 ms plateau below 50 K; T2n ~ 0.6 T1e at 50-80 K; m_S = +-3/2 'of similar order' where T1e > T2n | pristine 15N@C60 in crystalline C60, 2.5e15 spins/cm3, HPLC-purified, degassed (ensemble) | 10 (scan 10-80) | measurement | **valid** |  | published_measurement |
| LIT-BROWN2011-TRANSFER | Electron-nuclear state transfer and back in 15N@C60: quantum process tomography of the two-way transfer, normalised to an ordinary Hahn echo of the same electron dephasing time; includes storage, retrieval and storage-period losses, excludes state generation and measurement | process fidelity chi_II = 0.88 (plain pulses); state fidelities +X 0.898, +Y 0.893, +Z 0.956, -X 0.895, -Y 0.899, -Z 0.940; with BB1 mw pulses the +X STATE fidelity is 0.937 (no process tomography reported with BB1) | pristine 15N@C60 in crystalline C60, 2.5e15 spins/cm3 (ensemble) | not stated for the tomography (T2n and T2e quoted at 10 K) | measurement | **valid** |  | published_measurement |
| LIT-ROBLEDO2011-NV | NV electron spin initialisation and single-shot readout by resonant excitation at cryogenic temperature | initialisation error 0.3 +- 0.1 %; single-shot readout fidelity 93.2 +- 0.5 % (40 us window) | single NV centre in diamond (post-selected on charge state and resonance) | 8.6 | measurement | **valid** |  | published_measurement |
| LIT-NV-T1-300K | NV electron spin-lattice relaxation at room temperature and its temperature dependence | T1 = 6 ms at 300 K (bulk); gamma/Omega = 2 (two-phonon fit, Cambria) | bulk NV ensembles and single NVs in diamond | 300 (fit over temperature) | measurement | **valid** |  | published_measurement |
| LIT-MAURER2012-MEMORY | Room-temperature 13C nuclear memory in diamond under NV illumination | F = 0.87 after 1 s (weakest 1-sigma version 0.82 used as the C4 baseline) | single 13C near an NV in isotopically engineered diamond | 300 | measurement | **valid** |  | published_measurement |

## Strict evaluation program (PRs #6-#11)

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| STRICT-TRANSFER-ERROR | One-way electron-nuclear transfer error of N@C60 taken as 1 - sqrt(0.94) = 0.03 from 'the BB1 two-way process fidelity' | 0.03 per one-way transfer | 15N@C60 (strict library) |  | assumption | **superseded** | G0-SWAP-CONSTRAINT | none |

## Room-temperature program (PR #12)

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| RT-NOGO-300K | No architecture qualifies as a build candidate for an error-corrected logical qubit at 300 K; the closest (NV architecture A) is blocked by electron T1 jumps during electron-mediated gates | break-even needs T1 >= ~180 ms (30x the measured 6 ms), reached by the Cambria fit only at ~137 K | NV- with 14N readout and five 13C ([[5,1,3]]); SiC PL6; N@C60 | 300 | simulation | **refined** | P4-INTERACTION-BOUND | none |

## Architecture program (PR #13)

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| ARCH-ISLAND-PROJECTION | Nuclear-memory islands of deuterated N@C60-C9H8O at 5-10 K read through shallow NVs are the only feasible family; projected Lambda 2.4-2.7 (Stim baseline), ~3.0 (simplest variant), 3.7 (best design) | Lambda(5->7) 2.4-2.7; 3.0 / 3.7 threshold proxies | deuterated 14N@C60-C9H8O islands (modelled), NV-DEER readout | 5-10 | simulation | **superseded** | P2-ISLAND-LAMBDA | none |
| ARCH-STAGE3-D3 | Stage 3 / adversarial memories: surface d = 3 per-round errors (1.3-11 %) and Lambda 3->5 of 1.6-12.8; repetition-code Lambda 3->5 of 1.4-12.3 | baseline: d = 3 1.63e-2, Lambda 3->5 8.22 (surface); 9.40e-3, 5.95 (repetition) | 5 K island noise models (Stage 3 scenarios) | 5 | simulation | **artefact** | G0-LAMBDA35-CORRECTED | none |
| ARCH-NO-FEASIBLE-20-300K | No architecture is feasible at 20-300 K with the measured physics (binding: readout time x electron T1; N@C60 signal loss under NV laser at 300 K) |  | all families in the staged screen | 20-300 | simulation | **valid** |  | none |
| ARCH-M4A-LINCHPIN | M4a (ensemble ENDOR of the nitrogen at 5-20 K) decides nitrogen storage, the linchpin: Lambda moves from 1.07 without storage to 2.4-3.4 with it |  | nitrogen nuclear storage in the derivative | 5-20 | decision | **superseded** | P4-M4A-VOI | none |

## Phase II (PR #14)

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| P2-RT-BINDING | At 300 K the binding term is readout back-action on stored nuclear data; experiment E1 decides whether it can be suppressed |  | NV-13C registers (candidate B), SiC PL6 (candidate A) | 300 | simulation | **refined** | P3-PAIR-PROTECTION, P4-INTERACTION-BOUND | none |
| P2-ISLAND-LAMBDA | The 5 K N@C60 island keeps Lambda ~ 2.1 under ten hypotheses with a hypothetical 50 % per-round leakage-reduction unit (1.73 with the trajectory correction) | 2.08 [1.95, 2.22] (5->7 pooled), 2.14 [1.83, 2.51] (7->9); 1.73 [1.60, 1.86] trajectory-corrected | deuterated derivative island, 15N memory, NV-DEER readout, 323 us rounds (modelled) | 5 | simulation | **superseded** | P3-ISLAND-LAMBDA | none |
| P2-NO-LRU-FAILS | Without a leakage-reduction unit the island fails (Lambda < 1) | Lambda 0.92 (5->7); Phase III: 0.92 -> 0.48 (7->9) | island model | 5 | simulation | **valid** |  | none |
| P2-D3-LAMBDA35 | Island d = 3 per-round error and Lambda 3->5, described as 'pre-asymptotic, not used' | d = 3: 1.88e-2 (8154 / 150k); Lambda 3->5 6.48 [6.13, 6.85] | island model (Phase II baseline) | 5 | simulation | **artefact** | G0-LAMBDA35-CORRECTED | none |
| P2-BREAKEVEN | Model-internal break-even reached at d = 7 and 9 against the matched one-15N memory | d = 7: 1.41e-3 < 2.33e-3; d = 9: 6.9e-4 < 2.33e-3 | island model | 5 | simulation | **superseded** | P4-ISLAND-BREAKEVEN | none |

## Phase III (PR #15)

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| P3-OPTICS-VALIDATION | The explicit NV optical-cycle model reproduces four published measurements and an independent trajectory method | Maurer 2012 dark T2* 8.2 ms; illuminated T2* scaling; Unden 2016 0.95 after 20 resets; NV- fraction 0.753 | NV-13C, room temperature | 300 | simulation | **valid** |  | internal_cross_check |
| P3-PAIR-PROTECTION | A symmetric 13C pair (decoherence-free subspace) survives repeated NV optical readout 100-1000x better than a single 13C for dephasing; the residual is A_perp leakage | dephasing channel suppressed 100-1000x; depolarisation ~1x; 257 symmetric orbits | NV-13C pairs on real lattice sites | 300 | simulation | **refined** | P4-DARK-STATE | none |
| P3-CNOT-COST | The DFS-preserving CNOT (DD-CROT + RF-UROT) costs >= 4.4 % at 300 K, set by electron T1 during gates |  | NV-13C pairs | 300 | simulation | **superseded** | P4-CNOT-AXIS, P4-INTERACTION-BOUND | none |
| P3-513-NEEDS-DA | [[5,1,3]] on protected pairs needs a hyperfine difference dA for Z_L and is excluded by a lower bound |  | NV-13C pairs | 300 | derivation | **refined** | P4-AZIMUTH-ZL | none |
| P3-RT-DECISION | Room-temperature QEC: NO-GO for this architecture class; room-temperature protected memory: GO for E1 |  | NV-13C pairs | 300 | decision | **valid** |  | none |
| P3-LRU | The dipolar-flag leakage repair removes 97-99.7 % of leakage while inducing <= 2e-4 leakage and <= 2e-4 infidelity |  | S = 3/2 N@C60 with a referenced flag (modelled) | 5 | simulation | **superseded** | P4-FLAG-RESIDUAL, P4-ECHO-DEPHASING | none |
| P3-ISLAND-LAMBDA | With the explicit repair every 1-2 rounds the island keeps Lambda ~ 1.9-2.0 from d = 5 to 9 | 1.90-1.96 (5->7), 1.81-2.00 (7->9); eps_L(9) ~ 1.1e-3 per round | island model with explicit repair | 5 | simulation | **superseded** | P4-ISLAND-LAMBDA | none |
| P3-D3-LAMBDA35 | Island Lambda 3->5 of 3.8-5.4 with the repair, described as pre-asymptotic | e.g. 5.05 (25 nm, every round) | island model with explicit repair | 5 | simulation | **artefact** | G0-LAMBDA35-CORRECTED | none |
| P3-77K-PHASEFLIP | At 77 K a phase-flip code on protected pairs comes within 10 % of the best memory |  | NV-13C pairs | 77 | simulation | **refuted** | P4-NV-REGISTER-77K | none |
| P3-E1-RATIO | E1 prediction: pair/single decay ratio 0.0079 under repeated readout | 0.0079 | NV-13C pair site 1478 | 300 | simulation | **superseded** | P4-E1-RATIO | none |
| P3-M4A-VOI | M4a has the highest information per euro of the candidate experiments (~8) |  | nitrogen storage |  | decision | **superseded** | P4-M4A-VOI | none |

## Phase IV (PR #16)

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| P4-FLAG-RESIDUAL | A residual flag inverts the conditional repair (a healthy target leaks with p ~ 1); with the measured NV initialisation (0.3 %) or the simulated molecular reset, the induced leakage is ~10x Phase III's |  | S = 3/2 N@C60 with molecular or NV flag (modelled) | 5 | simulation | **valid** |  | internal_cross_check |
| P4-ECHO-DEPHASING | Phase III calibrated the random quasi-static phase per realisation, hiding a 13.4 % data dephasing over the repair window; an echo restores 0.9997 |  | N@C60 data molecule during repair (modelled) | 5 | simulation | **valid** |  | none |
| P4-NV-MEDIATED-RESET | An NV-mediated molecular flag reset is physically specified and simulated: 8.9 us, flagged->reference 0.972, reference->flagged 1.65e-3 |  | molecular flag + NV (modelled; never demonstrated) | 5 | simulation | **conditional** |  | none |
| P4-ISLAND-LAMBDA | Under the complete flag-reset channel (periodic repair, per-molecule flags, measured NV initialisation, window dephasing) the island keeps Lambda 1.3-1.7 (d = 5-9) | 1.3-1.7 | island model (Protocols A / A' / B) | 5 | simulation | **refined** | RP-ISLAND-LAMBDA-SIM | internal_cross_check |
| P4-ISLAND-BREAKEVEN | The island reaches model-internal break-even only in the best protocol (eps_L(9) 0.76-0.85 of the matched one-nitrogen memory) and loses it under the coherent-addition bound (1.45x) |  | island model | 5 | simulation | **conditional** |  | none |
| P4-CNOT-AXIS | Phase III's pair CNOT is coherently wrong: the members' DD axes differ by their hyperfine azimuth difference; fidelity 0.28-0.88 with ideal pulses. A DD-only CNOT reaches 0.9997 (site 1478) |  | NV-13C pairs (sites 1478, 1419, 904, 491, 1864) | 300 | simulation | **valid** |  | none |
| P4-INTERACTION-BOUND | Interaction-cost lower bound for any local control, t >= 1/(2 A_eff) (single-quantum electron qubit); with the measured T1(T), no symmetric orbit meets a per-gate budget at 300 K | 0 / 257 orbits at 300 K (SQ and DQ); site 1478: 40.2 us (SQ) | NV-13C symmetric pairs (257 orbits) | 300 | derivation | **refined** | RP-NV-NOGO-ALLSITES | none |
| P4-AZIMUTH-ZL | The azimuth difference breaks the pair's exchange symmetry: Z_L(2 dphi) and controlled-Z_L(4 dphi) are reachable without dA |  | NV-13C pairs | 300 | simulation | **valid** |  | none |
| P4-SOLVERS | GRAPE (exact gradients) and CRAB find no syndrome-extraction map above 0.69 fidelity at 2-6x the interaction bound (an upper bracket, not a proof) |  | NV-13C site 1478, 0.5 T | 300 | simulation | **valid** |  | none |
| P4-DARK-STATE | A symmetric pair has a dark zero-quantum phase under NV readout (leakage ~1e-9 per block) and a bright one (2x the mean): the protection is state-dependent |  | NV-13C pairs (three sites) | 300 | simulation | **open** |  | none |
| P4-E1-RATIO | E1 pair/single ratio 0.009-0.011 (flip protocol) or 0.029-0.035 (no flip), from per-block rates at a fixed number of blocks |  | NV-13C pair sites | 300 | simulation | **superseded** | G0-E1-DESIGN | none |
| P4-E1-YIELD | E1 register yield: 9.9 % of NVs host a usable symmetric pair (7.3-12.6 % under the model errors tested); 17-30 NVs to screen | 9.9 % (7.3-12.6 %) | NV in natural-abundance diamond | 300 | simulation | **conditional** |  | none |
| P4-NV-REGISTER-77K | With the corrected gates and the exact readout channel, the NV phase-flip code has Q/U >= 2.6 even at 77 K | Q/U = 12 (0.5 T), 2.6 (1 T) | NV-13C pairs, site 1478 | 77 | simulation | **valid** |  | none |
| P4-D3-ARTEFACT-FOUND | Lambda 3->5 ~ 5 in Phases II-III was a pymatching parallel-edge merge artefact under the ZZ channel at d = 3 |  | island noise model | 5 | simulation | **refined** | G0-DECODER-FIX | none |
| P4-M4A-VOI | M4a's value of information is prior-dependent: ~1.5 EUR per EUR with a stated prior for the derivative (6e-5 to 23 across the grid), not ~8 |  | nitrogen storage in the C9H8O derivative |  | simulation | **conditional** |  | none |

## Experimental Gate 0

| id | claim | value | specimen | T (K) | kind | status | superseded by | independent check |
|---|---|---|---|---|---|---|---|---|
| G0-DECODER-FIX | pymatching 2.4's DEM merge keeps the first parallel edge's observable label; a maximum-likelihood merge fixes it. Minimal reproduction (d = 3, Z 6.6e-3 + ZZ 1e-4, one round, exact): 1.983e-2 legacy vs 1.357e-3 corrected = optimal | 14.6x inflation at the minimal model; corrected within 3-4 % of the optimal decoder on island noise | d = 3 rotated surface memory under the island noise model | 5 | simulation | **valid** |  | internal_cross_check |
| G0-LAMBDA35-CORRECTED | Corrected Lambda 3->5 (same seeds and shots; legacy mode reproduces all 25 committed d = 3 points exactly) | Phase II 6.48 -> 2.35 [2.21, 2.50]; Phase III 5.05 -> 2.01 [1.89, 2.13]; Stage 3 baseline 8.22 -> 2.65 [2.36, 2.98]; repetition 5.95 -> 1.09 | island noise models | 5 | simulation | **valid** |  | internal_cross_check |
| G0-D5-UNAFFECTED | Only arch.qec_sim memories with ZZ > 0 at d = 3 have mislabelled parallel edges; every d >= 5 result, the strict screens, the NV register, the deep simulation and the discovery engine are unaffected |  | every circuit builder feeding a matching decoder |  | simulation | **valid** |  | none |
| G0-REPRODUCTION | 20 deterministic scripts of PRs #12-#16 reproduce their committed outputs on the Gate 0 code in legacy decoder mode; in ML mode only d = 3 entries change | legacy: 19 reproduced; 1 differs only by a key no committed script writes (documented in Phase II); ML: 213 mismatches, all d = 3 | software |  | simulation | **valid** |  | none |
| G0-E1-BLOCK-CONVERGENCE | The exposure channel traces the electron at block boundaries; composing short blocks underestimates the readout dephasing. One continuous block per exposure is converged; Phase IV's 200-repetition blocks underestimated the flip SQ rate by 8.6 % and the ZQ rate by 2.5 % | flip SQ 1.370e-3 -> 1.496e-3 per repetition (block 200 -> 4000); single-repetition blocks are 30x too low | NV-13C pair site 1478, 0.5 T | 300 | simulation | **valid** |  | none |
| G0-E1-DESIGN | E1 redesigned and pre-registered: per-repetition back-action rates with matched dynamic range, a laser-off control, receiver alternation, an RF-off control; criteria frozen with a hash; a standalone analysis package; synthetic false-protection scenarios never pass | predicted R = 0.0093 (flip, T1 grid), dZZ = +0.160 (mapped); T1 needs ~5-16 h of averaging, T3 25-84 h, T2 61-204 h (with / without a solid immersion lens) | NV-13C pair site 1478, 0.5 T (model) | 300 | simulation | **open** |  | none |
| G0-SWAP-CONSTRAINT | Brown 2011's two-way transfer decomposes into electron decoherence during the 10 us rf pulses (31-57 % of the coherence loss), microwave-pulse error (38 % of the +X loss) and rf-pulse error; its one-way floor with perfect pulses is 1.6-3.0 %. Ensemble data constrain but do not determine the single-molecule swap: the island's 1.2e-3 needs T2e >= ~2 ms under the swap and pulse errors <= ~1e-4 | process fidelity from the six states 0.870 (reported 0.88); pristine-like coherence gives a swap floor of 0.8-1.6 % | pristine 15N@C60 in C60 (data); single derivative molecule (island, scaled) | 10 (data); 5 (island) | derivation | **refined** | RP-BROWN-SIM, RP-ISLAND-SWAP-SIM | none |
| G0-ISLAND-REQUIREMENT | Under the complete flag-reset channel (Protocol A, design b, repair every 2 rounds), Lambda 5->7 > 1.3 needs a single-molecule swap error <= ~4e-3 and T2n >= 0.1 s; at the ensemble value (3e-2) Lambda < 1; no swap/T2n point beats the matched memory at d = 7 | Lambda 5->7: 1.55 (1.2e-3), 1.35-1.39 (4e-3), 1.13-1.19 (1e-2), 0.90-0.93 (3e-2) at T2n 0.1-0.135 s | island model | 5 | simulation | **conditional** |  | none |

## Provenance of each claim

### LIT-BROWN2011-T2N

- **Publications:** Brown et al., Phys. Rev. Lett. 106, 110504 (2011) (doi:10.1103/PhysRevLett.106.110504), arXiv:1011.5157 [arXiv v2: p.3 text and Fig. 3 inset (135 +- 13 ms, 10 K); Fig. 3 (10-80 K); Suppl. p.9 (m_S = +-3/2)]
- **Host:** C60 matrix; X-band (9-10 GHz), ~0.35 T, Bruker Elexsys, Oxford CF935
- **Outputs:** `configs/architecture/fullerene/n15_c60_literature.yaml` (commit 026efde)
- **Documents:** `docs/experimental_gate0/fullerene_gate.md`, `docs/phase4/m4a_lab_protocol.md`
- **Limitation:** pristine 15N@C60: not the C9H8O derivative, not 14N, not deuterated
- **Limitation:** ensemble; inhomogeneous NMR line 15 kHz; dipolar coupling between nuclei << 25 Hz (upper bound)

### LIT-BROWN2011-TRANSFER

- **Publications:** Brown et al., Phys. Rev. Lett. 106, 110504 (2011) (doi:10.1103/PhysRevLett.106.110504), arXiv:1011.5157 [arXiv v2: p.3 and Fig. 2 (chi, 0.88); Suppl. p.11 Fig. 8 (state fidelities), p.11-12 Figs. 9-10 (re-store, BB1 +X 0.937), p.7 (tau = 140 us)]
- **Host:** C60 matrix; X-band, ~0.35 T; mw pi 80 ns (TWT), rf pi 10 us (500 W); reference echo tau = 140 us
- **Outputs:** `configs/architecture/fullerene/n15_c60_literature.yaml` (commit 026efde)
- **Documents:** `docs/experimental_gate0/fullerene_gate.md`
- **Limitation:** ensemble, X-band 0.35 T: not the island's 0.05-0.15 T single-molecule swap
- **Limitation:** the authors attribute the infidelity mainly to transfer-pulse errors; electron decoherence during the two 10 us rf pulses is not separated
- **Note:** The repository recorded the 94 % as a 'BB1 two-way process fidelity' (n15_c60_literature.yaml en_gate; strict nc60_library.yaml). It is a single-state (+X) fidelity. See STRICT-TRANSFER-ERROR.

### LIT-ROBLEDO2011-NV

- **Publications:** Robledo et al., Nature 477, 574 (2011), arXiv:1301.0392
- **Host:** diamond
- **Outputs:** `configs/evidence/nv_diamond.yaml` (commit 77100f4)
- **Documents:** `docs/phase4/molecular_reset_physics.md`
- **Limitation:** requires charge-state and resonance pre-selection (CR check)

### LIT-NV-T1-300K

- **Publications:** Jarmola et al., Phys. Rev. Lett. 108, 197601 (2012); Cambria et al., Phys. Rev. Lett. 130, 256903 (2023)
- **Host:** diamond
- **Outputs:** `configs/evidence/nv_diamond.yaml` (commit 77100f4)
- **Documents:** `docs/rt_program/go_no_go.md`, `docs/phase4/alternative_nv_control.md`

### LIT-MAURER2012-MEMORY

- **Publications:** Maurer et al., Science 336, 1283 (2012)
- **Host:** diamond
- **Outputs:** `configs/evidence/nv_diamond.yaml` (commit 77100f4)
- **Documents:** `docs/rt_program/go_no_go.md`

### STRICT-TRANSFER-ERROR

- **Publications:** Brown et al., Phys. Rev. Lett. 106, 110504 (2011), arXiv:1011.5157
- **Host:** C60 matrix
- **Outputs:** `configs/strict/nc60_library.yaml`, `configs/architecture/fullerene/n15_c60_literature.yaml` (commit 026efde)
- **Documents:** `docs/experimental_gate0/fullerene_gate.md`
- **Limitation:** the 0.94 is a +X state fidelity with BB1, not a process fidelity; the measured two-way process fidelity is 0.88 (one-way process infidelity ~0.06 if split equally)

### RT-NOGO-300K

- **Code:** `scripts/rt_nv_slice.py`, `src/alphaqchip/qec/nv_rt_register.py`
- **Outputs:** `docs/rt_program/data/nv_slice.json#t1_scan` (commit f666c7d)
- **Documents:** `docs/rt_program/go_no_go.md`
- **Depends on:** P-NV-T1-300K
- **Limitation:** pre-registered verification gate v1; Phase III-IV later strengthened it

### ARCH-ISLAND-PROJECTION

- **Code:** `scripts/arch_stage3.py`, `scripts/arch_search.py`, `src/alphaqchip/arch/qec_sim.py`
- **Outputs:** `docs/arch_program/data/stage3.json#scenarios.baseline`, `docs/arch_program/data/pareto.json#front` (commit ad971b5)
- **Documents:** `docs/arch_program/G_decision.md`, `docs/arch_program/B_architectures.md`
- **Depends on:** P-14N-T2N-DERIVATIVE, P-EN-SWAP, P-SINGLE-MOLECULE-READOUT, P-DERIVATIVE-ELECTRON-T2, P-PLACEMENT
- **Limitation:** nine unmeasured hypotheses; no leakage model (added in Phase II)

### ARCH-STAGE3-D3

- **Code:** `scripts/arch_stage3.py`, `scripts/arch_adversarial.py`, `src/alphaqchip/arch/qec_sim.py`
- **Outputs:** `docs/arch_program/data/stage3.json#scenarios`, `docs/arch_program/data/adversarial.json` (commit ad971b5)
- **Documents:** `docs/arch_program/data/stage3.md`, `docs/arch_program/data/adversarial.md`

### ARCH-NO-FEASIBLE-20-300K

- **Code:** `scripts/arch_stage1.py`, `scripts/arch_stage2.py`
- **Outputs:** `docs/arch_program/data/stage1.json`, `docs/arch_program/data/stage2.json` (commit ad971b5)
- **Documents:** `docs/arch_program/G_decision.md`

### ARCH-M4A-LINCHPIN

- **Documents:** `docs/arch_program/G_decision.md`, `docs/arch_program/F_roadmap_experiments.md`
- **Depends on:** P-14N-T2N-DERIVATIVE
- **Limitation:** overlooked that the pristine 15N@C60 T2n was already measured (LIT-BROWN2011-T2N)

### P2-RT-BINDING

- **Code:** `scripts/phase2_backaction_whatif.py`, `scripts/phase2_candidates_ab.py`
- **Outputs:** `docs/phase2/data/backaction_whatif.json`, `docs/phase2/data/candidates_ab.json` (commit 7f5fe33)
- **Documents:** `docs/phase2/README.md`, `docs/phase2/architecture_comparison.md`
- **Depends on:** P-READOUT-BACKACTION

### P2-ISLAND-LAMBDA

- **Code:** `scripts/phase2_qec_metrics.py`, `src/alphaqchip/phase2/leakage.py`
- **Outputs:** `docs/phase2/data/qec_metrics.json#candidate_C_5K_island.baseline_pooled_5_7` (commit 7f5fe33)
- **Documents:** `docs/phase2/qec_validation.md`, `docs/phase2/experimental_decision.md`
- **Depends on:** P-14N-T2N-DERIVATIVE, P-EN-SWAP, P-SINGLE-MOLECULE-READOUT, P-DERIVATIVE-ELECTRON-T2, P-LEAKAGE-REPAIR
- **Limitation:** the LRU (H10) had no physical mechanism

### P2-NO-LRU-FAILS

- **Code:** `scripts/phase2_candidate_c.py`, `src/alphaqchip/phase2/leakage.py`
- **Outputs:** `docs/phase2/data/candidate_c.json#refined_100k_64k_shots` (commit 7f5fe33)
- **Documents:** `docs/phase2/no_go_audit.md`

### P2-D3-LAMBDA35

- **Code:** `scripts/phase2_qec_metrics.py`, `src/alphaqchip/phase2/leakage.py`
- **Outputs:** `docs/phase2/data/qec_metrics.json#candidate_C_5K_island.baseline_d3_to_d9.runs.3` (commit 7f5fe33)
- **Documents:** `docs/phase2/qec_validation.md`

### P2-BREAKEVEN

- **Code:** `scripts/phase2_qec_metrics.py`
- **Outputs:** `docs/phase2/data/qec_metrics.json#candidate_C_5K_island.baseline_d3_to_d9` (commit 7f5fe33)
- **Documents:** `docs/phase2/qec_validation.md`
- **Limitation:** genuine break-even undefined: no single-molecule memory demonstrated

### P3-OPTICS-VALIDATION

- **Code:** `scripts/phase3_optics_validation.py`, `src/alphaqchip/phase3/nv_optics.py`
- **Outputs:** `docs/phase3/data/optics_validation.json` (commit 3ea66f9)
- **Documents:** `docs/phase3/protected_pair_physics.md`, `docs/phase3/hardware_decision.md`

### P3-PAIR-PROTECTION

- **Code:** `scripts/phase3_pair_memory.py`, `src/alphaqchip/phase3/lattice_pairs.py`
- **Outputs:** `docs/phase3/data/pair_memory.json#symmetric` (commit 57965b0)
- **Documents:** `docs/phase3/protected_pair_physics.md`
- **Depends on:** P-PAIR-PROTECTION, P-READOUT-BACKACTION

### P3-CNOT-COST

- **Code:** `scripts/phase3_pair_gates.py`, `src/alphaqchip/phase3/pair_control.py`
- **Outputs:** `docs/phase3/data/pair_gates.json` (commit 04cfcb5)
- **Documents:** `docs/phase3/nv_encoded_control.md`

### P3-513-NEEDS-DA

- **Code:** `scripts/phase3_pair_qec.py`
- **Outputs:** `docs/phase3/data/pair_qec.json#five_qubit_lower_bound` (commit 04cfcb5)
- **Documents:** `docs/phase3/complete_qec_results.md`
- **Limitation:** the 'needs dA' part is wrong (P4-AZIMUTH-ZL); the exclusion still holds

### P3-RT-DECISION

- **Documents:** `docs/phase3/hardware_decision.md`

### P3-LRU

- **Code:** `scripts/phase3_nc60_lru.py`, `src/alphaqchip/phase3/nc60_lru.py`
- **Outputs:** `docs/phase3/data/nc60_lru.json` (commit 9e80ff3)
- **Documents:** `docs/phase3/nc60_leakage_repair.md`
- **Depends on:** P-FLAG-RESET
- **Limitation:** assumed a perfectly reset flag; calibrated the quasi-static phase per noise realisation

### P3-ISLAND-LAMBDA

- **Code:** `scripts/phase3_island_lru.py`
- **Outputs:** `docs/phase3/data/island_lru.json#scenarios` (commit ba1808e)
- **Documents:** `docs/phase3/nc60_leakage_repair.md`
- **Depends on:** P-FLAG-RESET, P-LEAKAGE-REPAIR

### P3-D3-LAMBDA35

- **Code:** `scripts/phase3_island_lru.py`
- **Outputs:** `docs/phase3/data/island_lru.json#scenarios` (commit ba1808e)
- **Documents:** `docs/phase3/nc60_leakage_repair.md`, `docs/phase3/complete_qec_results.md`

### P3-77K-PHASEFLIP

- **Code:** `scripts/phase3_pair_qec.py`
- **Outputs:** `docs/phase3/data/pair_qec.json#temperature_scan` (commit 04cfcb5)
- **Documents:** `docs/phase3/complete_qec_results.md`

### P3-E1-RATIO

- **Code:** `scripts/phase3_e1_protocol.py`
- **Outputs:** `docs/phase3/data/e1_protocol.json#e1_sites` (commit 04cfcb5)
- **Documents:** `docs/phase3/experimental_protocols.md`

### P3-M4A-VOI

- **Documents:** `docs/phase3/experimental_protocols.md`
- **Limitation:** used P(stop) ~ 0.4 [A] and ignored LIT-BROWN2011-T2N

### P4-FLAG-RESIDUAL

- **Code:** `scripts/phase4_flag_channel.py`, `src/alphaqchip/phase4/flag_channel.py`
- **Outputs:** `docs/phase4/data/flag_channel.json#transfer_tables` (commit b0c2e4d)
- **Documents:** `docs/phase4/critical_audit.md`, `docs/phase4/molecular_reset_physics.md`
- **Depends on:** P-NV-INIT-LOWT, P-FLAG-RESET

### P4-ECHO-DEPHASING

- **Code:** `scripts/phase4_flag_channel.py`
- **Outputs:** `docs/phase4/data/flag_channel.json#reproduction_phase3` (commit b0c2e4d)
- **Documents:** `docs/phase4/critical_audit.md`

### P4-NV-MEDIATED-RESET

- **Code:** `scripts/phase4_flag_channel.py`
- **Outputs:** `docs/phase4/data/flag_channel.json#molecule_reset` (commit b0c2e4d)
- **Documents:** `docs/phase4/molecular_reset_physics.md`
- **Depends on:** P-FLAG-RESET, P-NV-INIT-LOWT

### P4-ISLAND-LAMBDA

- **Code:** `scripts/phase4_island_repair.py`, `src/alphaqchip/phase4/island_sampler.py`
- **Outputs:** `docs/phase4/data/island_repair.json` (commit da116c6)
- **Documents:** `docs/phase4/critical_audit.md`
- **Depends on:** P-14N-T2N-DERIVATIVE, P-EN-SWAP, P-SINGLE-MOLECULE-READOUT, P-DERIVATIVE-ELECTRON-T2, P-FLAG-RESET, P-PLACEMENT
- **Limitation:** inherits H1-H9; d >= 5 only (unaffected by the d = 3 decoder artefact)
- **Limitation:** assumes a 1.2e-3 swap that the specified 14N swap does not reach (RP-ISLAND-SWAP-SIM)

### P4-ISLAND-BREAKEVEN

- **Code:** `scripts/phase4_island_repair.py`
- **Outputs:** `docs/phase4/data/island_repair.json` (commit da116c6)
- **Documents:** `docs/phase4/critical_audit.md`, `docs/phase4/experiment_budget_and_decision.md`
- **Depends on:** P-EN-SWAP, P-14N-T2N-DERIVATIVE

### P4-CNOT-AXIS

- **Code:** `scripts/phase4_nv_control.py`, `src/alphaqchip/phase4/nv_control.py`
- **Outputs:** `docs/phase4/data/nv_control_part1.json` (commit ac627b8)
- **Documents:** `docs/phase4/alternative_nv_control.md`

### P4-INTERACTION-BOUND

- **Code:** `scripts/phase4_nv_control.py`, `src/alphaqchip/phase4/nv_control.py`
- **Outputs:** `docs/phase4/data/nv_control_part2_part3_part4.json#interaction_bounds` (commit ac627b8)
- **Documents:** `docs/phase4/alternative_nv_control.md`
- **Depends on:** P-NV-T1-300K
- **Limitation:** claim 3 (any architecture) is not established; the bound's control space is local control of electron and pair (WS3 challenge)
- **Limitation:** evaluated on the 257 point-dipole orbits beyond 0.7 nm only; 26 nearer orbits pass the bound (RP-NV-NOGO-ALLSITES)

### P4-AZIMUTH-ZL

- **Code:** `scripts/phase4_nv_control.py`
- **Outputs:** `docs/phase4/data/nv_control_part2_part3_part4.json#azimuth_z_l` (commit ac627b8)
- **Documents:** `docs/phase4/alternative_nv_control.md`

### P4-SOLVERS

- **Code:** `scripts/phase4_nv_control.py`
- **Outputs:** `docs/phase4/data/nv_control_part5.json` (commit da116c6)
- **Documents:** `docs/phase4/alternative_nv_control.md`

### P4-DARK-STATE

- **Code:** `scripts/phase4_independent_qec.py`, `src/alphaqchip/phase4/nv_register.py`
- **Outputs:** `docs/phase4/data/independent_qec.json#dark_state_leakage` (commit 4084718)
- **Documents:** `docs/phase4/independent_qec_validation.md`
- **Depends on:** P-PAIR-PROTECTION
- **Note:** a prediction E1 can test (WS2)

### P4-E1-RATIO

- **Code:** `scripts/phase4_e1.py`, `src/alphaqchip/phase4/e1_sequence.py`
- **Outputs:** `docs/phase4/data/e1.json#signals` (commit 6d49904)
- **Documents:** `docs/phase4/e1_lab_protocol.md`
- **Limitation:** the single-nucleus decay saturates at matched exposure, so a single ratio can mislead; Gate 0 replaces it with per-repetition rates at matched dynamic range

### P4-E1-YIELD

- **Code:** `scripts/phase4_e1.py`
- **Outputs:** `docs/phase4/data/e1.json#yield` (commit 6d49904)
- **Documents:** `docs/phase4/e1_lab_protocol.md`

### P4-NV-REGISTER-77K

- **Code:** `scripts/phase4_independent_qec.py`, `src/alphaqchip/phase4/nv_register.py`
- **Outputs:** `docs/phase4/data/independent_qec.json#nv_register` (commit 4084718)
- **Documents:** `docs/phase4/independent_qec_validation.md`

### P4-D3-ARTEFACT-FOUND

- **Code:** `scripts/phase4_independent_qec.py`, `src/alphaqchip/phase4/frames.py`
- **Outputs:** `docs/phase4/data/independent_qec.json#frames_vs_stim_no_leakage.d3_artefact` (commit 4084718)
- **Documents:** `docs/phase4/independent_qec_validation.md`

### P4-M4A-VOI

- **Code:** `scripts/phase4_m4a.py`, `src/alphaqchip/phase4/m4a_model.py`
- **Outputs:** `docs/phase4/data/m4a.json#voi_baseline_derivative_prior` (commit 6d49904)
- **Documents:** `docs/phase4/m4a_lab_protocol.md`
- **Depends on:** P-14N-T2N-DERIVATIVE, P-15N-T2N-PRISTINE

### G0-DECODER-FIX

- **Code:** `src/alphaqchip/qec/dem_matching.py`, `src/alphaqchip/qec/exact_ml.py`, `scripts/gate0_decoder_audit.py`
- **Outputs:** `docs/experimental_gate0/data/decoder_correction.json#A_minimal_reproduction` (commit bcfd494)
- **Documents:** `docs/experimental_gate0/decoder_correction.md`
- **Note:** three implementations: exact syndrome-table ML decoder, corrected matching, Phase IV frame simulator

### G0-LAMBDA35-CORRECTED

- **Code:** `scripts/gate0_decoder_audit.py`
- **Outputs:** `docs/experimental_gate0/data/decoder_correction.json#D_historical_d3_reruns` (commit bcfd494)
- **Documents:** `docs/experimental_gate0/decoder_correction.md`

### G0-D5-UNAFFECTED

- **Code:** `scripts/gate0_decoder_audit.py`
- **Outputs:** `docs/experimental_gate0/data/decoder_correction.json#C_census` (commit bcfd494)
- **Documents:** `docs/experimental_gate0/decoder_correction.md`

### G0-REPRODUCTION

- **Code:** `scripts/gate0_reproduce.py`, `scripts/phase2_reproduce.py`
- **Outputs:** `docs/experimental_gate0/data/reproduction.json#summary` (commit f2bae92)
- **Documents:** `docs/experimental_gate0/pr_audit.md`
- **Limitation:** the slow island and flag-channel runs (10-70 min each) are not rerun; their reproduction is documented in the phases that produced them

### G0-E1-BLOCK-CONVERGENCE

- **Code:** `scripts/gate0_e1_predictions.py`, `src/alphaqchip/phase4/nv_register.py`
- **Outputs:** `docs/experimental_gate0/data/e1_predictions.json#convergence` (commit 9f497e9)
- **Documents:** `docs/experimental_gate0/review_package.md`
- **Limitation:** convergence checked to blocks of 4000 repetitions; the model's channel is level-averaged

### G0-E1-DESIGN

- **Code:** `src/e1_analysis/analyze.py`, `scripts/gate0_e1_predictions.py`
- **Outputs:** `docs/experimental_gate0/data/e1_predictions.json#flip`, `src/e1_analysis/criteria/e1_criteria_v1.json` (commit 9f497e9)
- **Documents:** `docs/experimental_gate0/e1_partner_protocol.md`, `docs/experimental_gate0/e1_rfq.md`
- **Depends on:** P-PAIR-PROTECTION, P-READOUT-BACKACTION
- **Limitation:** no laboratory, quotation or data exist
- **Limitation:** the predictions inherit the Phase III optical model and the site-1478 geometry

### G0-SWAP-CONSTRAINT

- **Publications:** Brown et al., Phys. Rev. Lett. 106, 110504 (2011) (doi:10.1103/PhysRevLett.106.110504), arXiv:1011.5157
- **Code:** `scripts/gate0_fullerene_gate.py`
- **Outputs:** `docs/experimental_gate0/data/fullerene_gate.json#A_brown_decomposition`, `docs/experimental_gate0/data/fullerene_gate.json#B_island_swap_scaling` (commit 487a16b)
- **Documents:** `docs/experimental_gate0/fullerene_gate.md`
- **Depends on:** P-EN-SWAP, P-DERIVATIVE-ELECTRON-T2
- **Limitation:** first-order decomposition (dephasing floor plus pulse terms); the tomography temperature and storage time are not stated in the paper
- **Limitation:** the pulse-level simulation (RP-BROWN-SIM) confirms the T2e floor but not the 38 % microwave / 31-57 % T2e split, which the published data do not determine

### G0-ISLAND-REQUIREMENT

- **Code:** `scripts/gate0_fullerene_gate.py`, `src/alphaqchip/phase4/island_sampler.py`
- **Outputs:** `docs/experimental_gate0/data/fullerene_gate.json#C_requirement_scan` (commit 487a16b)
- **Documents:** `docs/experimental_gate0/fullerene_gate.md`, `docs/experimental_gate0/m4a_specification.md`
- **Depends on:** P-EN-SWAP, P-14N-T2N-DERIVATIVE, P-FLAG-RESET, P-SINGLE-MOLECULE-READOUT, P-PLACEMENT
- **Limitation:** model-internal, conditional on H1-H9; d = 5 and 7 only (40k / 24k shots)

### RP-NV-DFT-VALIDATION

- **Publications:** Felton et al., Phys. Rev. B 79, 075203 (2009) (doi:10.1103/PhysRevB.79.075203)
- **Code:** `src/alphaqchip/quantum_chemistry/nv_cluster.py`, `scripts/real_nv_hyperfine.py`
- **Outputs:** `docs/real_physics/data/nv_dft_c33_b3lyp.json#validation` (commit d74cc84)
- **Documents:** `docs/real_physics/README.md`
- **Limitation:** 33-carbon cluster: tensors trusted to 0.26 nm (DFT) and beyond 0.6 nm (dipolar field of the spin density); 0.26-0.6 nm not resolved
- **Limitation:** unrelaxed geometry; B3LYP; contracted basis (contact densities ~10 % low at the cusp)
- **Limitation:** a larger cluster (C85, C145) needs more memory than this machine has

### RP-NV-NOGO-ALLSITES

- **Code:** `src/alphaqchip/realphys/nv_sites.py`, `scripts/real_nv_nogo.py`
- **Outputs:** `docs/real_physics/data/nv_nogo_c33.json#summary` (commit d74cc84)
- **Documents:** `docs/real_physics/README.md`
- **Depends on:** P-NV-T1-300K
- **Limitation:** the near-pair closure uses a speed-limit estimate t >= 1/(4 (A_perp + Omega_rf)); a protocol 4x faster would reopen near pairs at 3 T
- **Limitation:** fields above ~18 T are not excluded
- **Limitation:** ground-state tensors also used for the excited state and NV0 (chi = 1), as in Phase III

### RP-BROWN-SIM

- **Publications:** Brown et al., Phys. Rev. Lett. 106, 110504 (2011) (doi:10.1103/PhysRevLett.106.110504), arXiv:1011.5157
- **Code:** `src/alphaqchip/realphys/transfer.py`, `scripts/real_swap_dynamics.py`
- **Outputs:** `docs/real_physics/data/brown2011_budget.json#sets`, `docs/real_physics/data/brown2011_calibration_grid.json#rows` (commit d74cc84)
- **Documents:** `docs/real_physics/README.md`
- **Limitation:** the selective-pulse length, B1 spreads, phase cycling and tomography readout are not reported; they are calibration parameters (chi2 22.5 for 4 data points at sigma 0.007)

### RP-ISLAND-SWAP-SIM

- **Code:** `src/alphaqchip/realphys/island_swap.py`, `scripts/real_island_swap.py`
- **Outputs:** `docs/real_physics/data/island_swap_designed_exact.json#error`, `docs/real_physics/data/island_swap_scan.json#rows` (commit d74cc84)
- **Documents:** `docs/real_physics/README.md`
- **Depends on:** P-DERIVATIVE-ELECTRON-T2
- **Limitation:** uses the island's own noise numbers (H1: 12.6 kHz quasi-static, T2 2.09 ms)
- **Limitation:** 14N quadrupole set to zero (unmeasured)
- **Limitation:** simple pulse shapes; a 14N optimal-control swap is untested
- **Limitation:** the 15N-labelled derivative has not been made

### RP-ISLAND-LAMBDA-SIM

- **Code:** `scripts/real_island_lambda.py`, `scripts/gate0_fullerene_gate.py`, `src/alphaqchip/phase4/island_sampler.py`
- **Outputs:** `docs/real_physics/data/island_lambda_at_simulated_swap.json#rows` (commit d74cc84)
- **Documents:** `docs/real_physics/README.md`
- **Depends on:** P-14N-T2N-DERIVATIVE, P-FLAG-RESET, P-SINGLE-MOLECULE-READOUT, P-PLACEMENT, P-DERIVATIVE-ELECTRON-T2
- **Limitation:** model-internal, conditional on H1-H9 apart from the swap
- **Limitation:** d = 5 and 7 only (40k / 24k shots)

### RTQ-SU4-CONTROL

- **Code:** `src/alphaqchip/realphys/ququart.py`, `scripts/rtq_spin_model.py`
- **Outputs:** `docs/rt_ququart/data/spin_model.json#controllability` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`
- **Limitation:** controllability in principle; says nothing about gate speed or fidelity
- **Limitation:** 14N quadrupole and hyperfine anisotropy set to zero (unmeasured)

### RTQ-GATE-TIME-RT

- **Code:** `src/alphaqchip/realphys/ququart.py`, `scripts/rtq_spin_model.py`
- **Outputs:** `docs/rt_ququart/data/spin_model.json#su4_gate_budget_14N`, `docs/rt_ququart/data/spin_model.json#best_orientation` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`
- **Depends on:** P-RT-SINGLE-MOLECULE-COHERENCE
- **Limitation:** first-order Gaussian selectivity at 1e-3 crosstalk, confirmed by exact 12-level pulses at the design length
- **Limitation:** gate errors as t/T2 scalings, not optimal control
- **Limitation:** ensemble powder T2 values (Chen 2026 preprint)

### RTQ-NV-PUMP-SIM

- **Code:** `src/alphaqchip/realphys/ququart_nv.py`, `scripts/rtq_route_a.py`
- **Outputs:** `docs/rt_ququart/data/route_a.json#pumping.sensitivity`, `docs/rt_ququart/data/route_a.json#matching.conditions` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`
- **Depends on:** P-OPTICAL-BACKACTION-N-SPIN, P-RT-SINGLE-MOLECULE-COHERENCE, P-PLACEMENT
- **Limitation:** optical backaction and photodestruction of the N spin are unmeasured (they decide the route)
- **Limitation:** population model with Markovian dephasing; cross-sections illustrative
- **Limitation:** NV reset polarisation at the excited-state anticrossing (~51 mT) not quantified

### RTQ-READOUT-SIM

- **Code:** `src/alphaqchip/realphys/ququart_nv.py`, `scripts/rtq_route_a.py`
- **Outputs:** `docs/rt_ququart/data/route_a.json#readout` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`
- **Depends on:** P-SINGLE-MOLECULE-READOUT, P-OPTICAL-BACKACTION-N-SPIN
- **Limitation:** bit-error model, not cross-checked by exact simulation
- **Limitation:** 13C readout fidelity from Dreau et al. 2013 (0.2 T)

### RTQ-THERMAL-SEPARABLE

- **Code:** `src/alphaqchip/realphys/ququart_pair.py`, `scripts/rtq_pair.py`
- **Outputs:** `docs/rt_ququart/data/pair.json#phi4.separable_radius`, `docs/rt_ququart/data/pair.json#phi4.thermal_ball` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`
- **Limitation:** applies to thermal (and any) states inside the ball; for pumped states it is only a necessary condition

### RTQ-PAIR-PHI4-SIM

- **Code:** `src/alphaqchip/realphys/ququart_pair.py`, `scripts/rtq_pair.py`
- **Outputs:** `docs/rt_ququart/data/pair.json#cz_scan`, `docs/rt_ququart/data/pair.json#phi4.rows` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`
- **Depends on:** P-PLACEMENT, P-OPTICAL-BACKACTION-N-SPIN
- **Limitation:** phenomenological echo dephasing with the measured order scaling
- **Limitation:** local gate errors as t/T2 estimates
- **Limitation:** placement at 5-8 nm with orientation control is hypothetical

### RTQ-PROCESSOR-VERDICT

- **Code:** `scripts/rtq_world_model.py`
- **Outputs:** `docs/rt_ququart/world_model.yaml` (commit 39b4f0d)
- **Documents:** `docs/rt_ququart/README.md`, `docs/rt_ququart/ooda_log.md`, `docs/rt_ququart/evidence_matrix.md`
- **Depends on:** P-OPTICAL-BACKACTION-N-SPIN, P-SINGLE-MOLECULE-READOUT
- **Limitation:** rests on a preprint (Chen 2026, SI missing) and on correlated evidence from one group
- **Limitation:** reversible: X1 passing would reopen route A

## Parameters and evidence coverage

| parameter | system | status | evidence | related records acknowledged |
|---|---|---|---|---|
| P-15N-T2N-PRISTINE: 15N nuclear T2 (storage) | pristine 15N@C60 in C60, 10 K | **measured** | configs/architecture/fullerene/n15_c60_literature.yaml#params.nuclear.coherence.T2_hahn | 0 |
| P-14N-T2N-DERIVATIVE: 14N nuclear T2 in the (deuterated) C9H8O derivative at 5 K (island hypothesis H2) | 14N@C60-C9H8O derivative | **missing** |  | 2 |
| P-EN-SWAP: electron-nitrogen swap error per transfer, single molecule, 0.05-0.15 T (island H3: 1.2e-3 at 6 mT) | single derivative molecule | **assumed** |  | 3 |
| P-SINGLE-MOLECULE-READOUT: single-shot spin readout of one N@C60-family molecule through an NV (island H4) | single molecule on diamond | **missing** |  | 3 |
| P-DERIVATIVE-ELECTRON-T2: electron coherence of the deuterated C9H8O derivative at 5 K (island H1) | 14N@C60-C9H8O, deuterated | **missing** |  | 2 |
| P-PLACEMENT: deterministic placement of single molecules at ~4.3 nm pitch over shallow NVs | molecule array on diamond | **missing** |  | 1 |
| P-NV-INIT-LOWT: NV electron spin initialisation error at cryogenic temperature | single NV, 8.6 K | **measured** | nv.init.electron.resonant.lowT | 0 |
| P-NV-T1-300K: NV electron T1 at 300 K and gamma/Omega | NV in diamond | **measured** | nv.T1.rt, nv.relaxation.gamma_over_omega.rt | 0 |
| P-PAIR-PROTECTION: survival of a symmetric 13C pair (DFS) under repeated NV optical readout at 300 K | NV-13C pair | **missing** |  | 1 |
| P-READOUT-BACKACTION: dephasing of a stored 13C by NV optical readout cycles at 300 K | NV-13C | **assumed** |  | 1 |
| P-FLAG-RESET: reset of a molecular flag spin (island repair) in < 10 us with < 1e-3 residual | N@C60 flag molecule | **missing** |  | 0 |
| P-LEAKAGE-REPAIR: a physical leakage-reduction operation for S = 3/2 N@C60 qubits | N@C60 island | **missing** |  | 0 |
| P-OPTICAL-BACKACTION-N-SPIN: scrambling and destruction of the encapsulated N spin per absorbed photon at 295 K (N@C60-C9H8O), under NV-reset and readout illumination | N@C60-C9H8O | **missing** |  | 4 |
| P-RT-SINGLE-MOLECULE-COHERENCE: T1, T2 and T2* of one N@C60-C9H8O molecule at 295 K (on a diamond surface) | single N@C60-C9H8O | **missing** |  | 0 |

**Coverage check:** 0 unacknowledged records, 0 missing evidence links.

**Acknowledged related evidence** (why each record does not settle the parameter):

- P-14N-T2N-DERIVATIVE / `configs/architecture/fullerene/n15_c60_literature.yaml#params.nuclear.coherence.T2_hahn`: Brown 2011 measured pristine 15N@C60 in a C60 matrix: 135 +- 13 ms at 10 K, a ~130 ms plateau below 50 K. The island stores in 14N (I = 1, quadrupolar) inside the C9H8O derivative (an adduct, D = 17 MHz, a 1H or 2H bath), so isotope, molecule and bath all differ. It anchors the order of magnitude but does not measure the derivative; M4a does (m4a_specification.md). Phases II-III wrongly treated the nitrogen T2 as wholly unmeasured.
- P-14N-T2N-DERIVATIVE / `configs/architecture/fullerene/n15_c60_literature.yaml#params.nuclear.coherence.T1`: A heuristic scaling of 14N@C60 in CS2 at 190 K (T1n = 50 ms) to 300 K; neither a low-temperature measurement nor the derivative.
- P-EN-SWAP / `configs/architecture/fullerene/n15_c60_literature.yaml#params.en_gate.control_error`: Derived in the repository from Brown 2011's BB1 +X state fidelity (0.937), mislabelled as a two-way process fidelity (LIT-BROWN2011-TRANSFER, STRICT-TRANSFER-ERROR). The measurement is an ensemble two-way process fidelity of 0.88 at X-band (0.35 T), storage losses included. It constrains but does not determine the single-molecule swap at 0.05-0.15 T; G0-SWAP-CONSTRAINT decomposes it.
- P-EN-SWAP / `configs/strict/nc60_library.yaml#molecule.transfer_control_error`: The strict library's copy of the same 0.03 (same mislabel); see the en_gate record above and G0-SWAP-CONSTRAINT.
- P-EN-SWAP / `configs/strict/nc60_library.yaml#molecule.transfer_duration`: Brown 2011's pulse times at 0.35 T (80 ns mw + 10 us rf). The island's swap uses its own field and B1, so this is not its duration or error; G0-SWAP-CONSTRAINT uses it to estimate the electron-decoherence share of Brown's infidelity.
- P-SINGLE-MOLECULE-READOUT / `nc60.single_molecule_readout`: Records the absence of single-molecule spin readout at room temperature; it confirms the parameter is missing.
- P-SINGLE-MOLECULE-READOUT / `nc60.single.nv_deer.4K`: Pinto 2020 detected and coherently drove one 14N@C60 through a shallow NV by DEER at 4.7 K (0.29 MHz at 5.6 nm). This is averaged detection over many repetitions, not a single-shot readout of the molecule's state at the fidelity and speed the island assumes (H4). It is the closest demonstration and the starting point of M4b.
- P-SINGLE-MOLECULE-READOUT / `nc60.single.rt_laser_loss`: A negative observation at 300 K (the signal is lost under the NV laser). It concerns room temperature, not the island's 5 K readout, and supports ARCH-NO-FEASIBLE-20-300K.
- P-DERIVATIVE-ELECTRON-T2 / `nc60.c9h8o.T2_hahn.rt`: Protonated derivative at room temperature, ensemble powder (preprint, not peer reviewed). The island needs the deuterated derivative at 5 K, which no record measures; the island uses a CCE prediction.
- P-DERIVATIVE-ELECTRON-T2 / `nc60.c9h8o.T2_dd.rt`: Same specimen and conditions as the Hahn record (protonated, room temperature, powder); not the deuterated derivative at 5 K.
- P-PLACEMENT / `configs/architecture/fullerene/n15_c60_literature.yaml#params.link.distance`: A crystal lattice spacing (Materials Project) whose note records that deterministic placement of single molecules is hypothetical; it confirms the parameter is missing.
- P-PAIR-PROTECTION / `nv.memory.protected_pair.reiserer`: Reiserer 2016 (abstract-level record): a qubit in a decoherence-protected subspace of two 13C kept coherence over > 1000 entangling attempts with electron resets in a cryogenic network node. Same protection mechanism, different perturbation (electron-reset dephasing, cryogenic) from 300 K optical readout. It is prior art that E1 must cite and that narrows E1's novelty to room-temperature readout back-action and the dark ZQ phase.
- P-READOUT-BACKACTION / `nv.13C.T2star.illuminated.rt`: Maurer 2012: one 13C under continuous green illumination with dissipative decoupling (isotopically purified diamond, 295 K), T2* 0.53 s. The Phase III optical model reproduces it (P3-OPTICS-VALIDATION), but it is not the dephasing of stored data by repeated readout cycles of a natural-abundance register, which remains a model.
- P-OPTICAL-BACKACTION-N-SPIN / `nc60.single.rt_laser_loss`: Pinto 2020: the single pristine N@C60 signal vanished at 300 K under the NV readout laser. A negative observation without dose, rate or per-photon numbers, on pristine N@C60, not the derivative; it makes the parameter decisive but does not measure it.
- P-OPTICAL-BACKACTION-N-SPIN / `nc60.photostability.cw532`: Eckardt 2015 (abstract-level): N@C60 ensembles lose the spin signal within minutes under high-power CW 532 nm, less with pulsed light. No intensities or yields were available, so no per-photon destruction or scrambling probability follows; pristine N@C60, not the derivative.
- P-OPTICAL-BACKACTION-N-SPIN / `nc60.photostability.pyrrolidine`: Liu 2011 (abstract-level): an exohedral pyrrolidine adduct lowers N@C60 photostability. A warning for adduct derivatives such as C9H8O, but the C9H8O derivative is untested and no per-photon numbers are given.
- P-OPTICAL-BACKACTION-N-SPIN / `nc60.photostability.solvents`: Farrington 2011 (abstract-level): UV (254/365 nm) decomposition of N@C60 in solution is solvent dependent. Different wavelengths, solution phase and pristine N@C60; it does not give the 532-637 nm solid-state per-photon yields that route A needs.
