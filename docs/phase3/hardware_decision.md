# Hardware decision (Phase III)

Date: 2026-10-12. It builds on:
- `protected_pair_physics.md`, `nv_encoded_control.md`, `complete_qec_results.md`;
- `nc60_leakage_repair.md`, `experimental_protocols.md`.

**Evidence categories:**
- **[V]** verified measurement (an evidence record);
- **[D]** derived result (analytic);
- **[N]** numerical prediction (a validated model);
- **[A]** assumption;
- **[—]** missing evidence.

## The eight questions

### 1. Can a protected nuclear pair at 300 K preserve a quantum state through repeated NV optical readout?

**Yes, by prediction; not yet measured.**

| category | content |
|---|---|
| [N] | Per 200-repetition readout block at 0.5 T, symmetric (C3v) pairs lose 2.8e-4 (best sites) to 3.4e-3 (median), against 0.38 for a single 13C. That is 100-1000x suppression of the readout dephasing. The residual is leakage: A_perp depolarisation, ∝ repetitions / B^2. |
| [D] | The noise projection onto {\|01>, \|10>}: dephasing ∝ dA_zz, which is zero by symmetry; the A_perp terms cause leakage, which is unprotected. |
| [V] | The model is validated on the Maurer 2012 dark T2* (8.2 ms), the illuminated T2* scaling, Unden 2016 (0.95 after 20 resets), the NV- fraction 0.753, and independent trajectories. |
| [A] | The NV0 hyperfine and spin-flip rate of distant 13C are the largest uncertainty (factor 0.4-1.7 on the pair error). |
| [—] | Any protected-pair measurement at room temperature. E1 is the test. |

### 2. Can it be encoded, operated on, decoded and re-encoded without eliminating the gain?

**No at 300 K. Plausible at ≤ 77-120 K.**

| category | content |
|---|---|
| [N] | The DFS-preserving controlled-X_L (joint DD CROT + selective RF UROT) costs 4.4 % at best and 10-30 % typically at 300 K: the CROT is 100-1300 us (2-11 % T1 jumps), the UROT 254 us (2.3 %). Control errors (finite pulses, drift, detuning) are only 1e-5 to 3e-3. |
| [D] | A CROT alone leaks the code space. DD cannot make unconditional transverse rotations (none found in 200,000 tau values). Selective control needs t ≥ 1 / (2 \|df\|). Symmetric pairs allow only X-type logical operations and heralded \|+_L>. Arbitrary encoding and Z_L need symmetry breaking (dA), which costs 1/(2 dA) in mS = -1. |
| [V] | NV T1(T) (Cambria fit; 5.36 ms at 300 K), gamma / Omega. |
| [A] | The second data pair is the only explicit spectator in the gate design. RF in mS = -1 is the UROT channel. |
| [—] | Gate fidelities on any 13C pair at room temperature. |

### 3. Does a physically implementable [[5,1,3]] cycle beat the best appropriate unencoded memory?

**No.**

| category | content |
|---|---|
| [N] | The controlled-Z_L exposure alone gives 0.12-0.68 per round at 300 K (dA 0.3-3 kHz) and ≥ 1.35e-3 at 100 K for dA ≤ 1 kHz. Both exceed the best unencoded memory per round (~1e-3) before any other error. The phase-flip diagnostic reaches 1.20e-3 against 1.11e-3 only at 77 K with 100x collection [W]. |
| [D] | Protection and Z_L control share the same coupling (dA): one cannot have both. |
| [—] | A protection-compatible Z_L handle. Electric and strain routes were rejected [A]. |

### 4. What exact physical changes are still required?

See the bill of requirements below. In short:
1. T ≤ 77-120 K (T1 ≥ 0.4-10 s), or gates ≥ 10x faster at the same selectivity;
2. ≥ 100x photon collection, or a different readout physics;
3. readout leakage ≤ 3e-4 per block (B ≥ 1 T, or sites with A_perp ≤ 6 kHz);
4. a 13C-bath T2 ≥ 1 s per member;
5. for [[5,1,3]], a new Z_L control mechanism;
6. for scaling, inter-register links with ≤ 1e-3 error at ≥ 1 kHz.

### 5. Is the proposed molecular LRU implementable with demonstrated interactions?

**Yes in kind; unproven in degree.**

| category | content |
|---|---|
| [N] | The dipolar-flag conditional satellite repair (exact simulation) gives detection 0.972 (NV flag) / 0.994 (molecule flag), repair 0.972-0.997, false positive 5e-3, induced leakage and qubit infidelity each ≤ 2e-4 (with the NV flag referenced in -1, or a molecule flag), 14.8 us coherent. |
| [V] | The interaction types are demonstrated: NV-DEER coupling to a single N@C60 at 4.7 K; selective satellite EPR pulses; resonant single-NV readout. |
| [A] | J = 0.8 MHz at 4 nm, single-molecule spectral resolution, NV quasi-static noise ≤ 50 kHz. |
| [—] | Any single-molecule leakage measurement. |

### 6. Does the 5 K island retain logical-error suppression under those operations?

**Yes, conditionally.**

| category | content |
|---|---|
| [N] | With the explicit repair every 1-2 rounds at the 25 nm schedule, Lambda = 1.90-1.96 (5→7) and 1.81-2.00 (7→9). Without removal it is 0.92 → 0.48. eps_L(9) ≈ 1.1e-3 per round (468-613 us rounds), below the matched single-15N memory (3.4-4.4e-3): model-internal break-even only. |
| [D] | The repair removes far more leakage than it creates (it induces about 4.8e-4 per application, half leakage, half depolarising, including a parked neighbour at 25 nm). Its cost is time (+73-290 us per round). |
| [A] | H1-H9; J ≈ 0.8 MHz at 4 nm; single-molecule spectral resolution; NV noise ≤ 50 kHz; Pauli twirl (the trajectory bracket would lower Lambda by ~20 %). |
| [—] | Any single-molecule operation, readout or repair; the 15N T2n (M4a); the 5 K bath (M1). |

### 7. Which experiment has the greatest expected information gain per euro?

**M4a**: ensemble ENDOR of the molecular nitrogen at 5 K, including the \|3/2>-vs-\|1/2>
storage ratio (predicted 2.33).
- It costs EUR 10-20k and takes 1-3 months.
- It stops the island program with prior probability ~0.4 [A].
- Expected avoided spend is ~8 euros per euro.

**E1** (NV protected pair at 300 K) is next: ~3 per euro; it also measures the NV0 coupling.
Then **M1** (~2-3 per euro).

### 8. Which concrete register should be built or characterised first?

**Characterise; build nothing:**
- one NV in natural-abundance diamond at 0.50 T, room temperature;
- a C3v-symmetric 13C pair with \|A_zz\| 5-10 kHz and A_perp 5-12 kHz. Model sites: orbit 1478
  (6.03 / 10.86 kHz, r 0.95 nm) and orbit 1419 (7.18 / 5.03 kHz). 10 % of NVs carry such a
  pair, 22 % for a 4-15 kHz window;
- the protocol is E1.

In parallel, M4a on the deuterated derivative at 5 K.

## Bill of requirements (component level)

| component | requirement | status today | source |
|---|---|---|---|
| NV electron T1 | ≥ 0.4 s (gates) → T ≤ 120 K; ≥ 10 s at 77 K for margin | 5.4 ms at 300 K [V] | Cambria fit |
| 13C pair site | C3v pair, A_zz 5-10 kHz, A_perp 5-12 kHz | 10-22 % of NVs [N] | lattice search |
| field | 0.5 T (1 T to quarter the leakage), aligned ≤ 0.5 degree | standard | — |
| MW | 11 GHz (0.5 T) or 25 GHz (1 T), Rabi ≥ 30 MHz, 10-20 % duty, thermal drift tracked | demanding | — |
| AWG timing | ≤ 100 ps (0.5 T), ≤ 25 ps (1 T) | available (10 / 40 GS/s) | — |
| RF | selective UROT: 2 kHz Rabi at f(-1), 254 us; global X_L: ≥ 10 kHz | standard | — |
| readout | 200 repetitions at ≤ 3 % error (100x collection) | 1x: 20,000 at 4 % [V] | [W] |
| 13C bath | T2 ≥ 1 s per member (MREV-type decoupling) | ~1 s with MREV [V] | Maurer 2012 |
| leakage readout per block | ≤ 3e-4 (phase-flip break-even at 77 K) | predicted 1.2e-3 at 0.5 T [N] | E1 |
| Z_L control for [[5,1,3]] | protection-compatible | none [—] | — |
| inter-register link | ≤ 1e-3 error, ≥ 1 kHz | 0.67 dipolar pair, 2 % yield (300 K); remote: cryogenic [V] | Dolde 2013; nv.remote_* |
| N@C60 island | J ≈ 0.8 MHz at 4 nm, an NV per ancilla, two spectral classes, deterministic placement | none demonstrated [—] | — |

## Experimental sequence

| step | when | experiment | go if | stop if |
|---|---|---|---|---|
| 1 | month 0-2 | E1 (NV, 300 K) | pair / single ratio ≤ 0.1 (predicted 0.004-0.008) | ratio > 0.1, or pair error per block > 1e-2 |
| 2 | month 0-3 | M4a (ENDOR, 5 K) | T2n ≥ 17 ms (≥ 0.1 s for margin); \|3/2> / \|1/2> ratio ≈ 2.3 | T2n < 17 ms |
| 3 | month 2-9 | M1 + a 5 K bath point | bath ≤ 3x the CCE prediction | ≥ 3x worse |
| 4 | after 1-3 | design review: an NV-pair register at ≤ 100 K (LN2) vs the island (M4b) | the go criteria above | — |
| 5 | not before 4 | any fabrication [Hard to Reverse] | — | — |

## Uncertainty table

| quantity | central | range | dominant source |
|---|---|---|---|
| pair error per 200-repetition block (0.5 T, site 1478) | 1.23e-3 | 5.4e-4 to 2.4e-3 (envelope of the one-at-a-time variations); 5.1e-4 to 3.0e-3 (±1 sigma, log-normal budget) | NV0 hyperfine and flip rate [A]; field tilt |
| pair / single ratio (E1) | 0.0079 | 0.0030-0.021 (±1 sigma, log-normal budget) | same |
| CNOT_e→pair at 300 K (best site) | 4.4e-2 | 4.4e-2 to 0.31 (site) | T1 [V], selectivity [D] |
| phase-flip Q at 77 K (site 1478, 200 repetitions) | 1.20e-3 | ±2 % statistics; x0.7-1.4 with the leakage range | leakage per block [N] |
| [[5,1,3]] lower bound at 100 K (dA 1 kHz) | 1.35e-3 | — | T1(T) fit [V] |
| LRU repair success (molecule flag) | 0.997 | 0.99-0.998 | pulse length, flag noise [A] |
| LRU induced leakage per application (improved design) | 1.8e-4 (NV flag) / 3e-5 (molecule flag) | to 1.84e-4 / 8e-5 with a parked neighbour at 25 nm; 5.5e-4 at 80 kHz NV noise | spectator geometry, NV noise [A] |

## Go / no-go

| track | decision | label |
|---|---|---|
| room-temperature QEC with NV-13C protected pairs | **NO-GO**: gate T1 costs eliminate the gain at any readout suppression | [Hard to Reverse] for this architecture class at 300 K |
| room-temperature protected memory (E1) | **GO** (characterisation, EUR 10-30k) | [Reversible] |
| NV protected-pair register at ≤ 100 K | **CONDITIONAL** on E1 plus a collection plan (100x) | [Reversible] |
| 5 K N@C60 island with the explicit LRU | **CONDITIONAL**: Lambda ≈ 1.9-2.0 in simulation with a physical repair; decided by M4a, then M1 | [Reversible] until M4b |
| [[5,1,3]] on protected pairs | **NO-GO** without a new Z_L mechanism | — |

No positive breakthrough is claimed. The only room-temperature element with a positive
prediction is the protected memory itself, and E1 tests it.
