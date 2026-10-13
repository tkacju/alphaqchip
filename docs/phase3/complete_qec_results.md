# Complete QEC results (Phase III, A4 and B3)

> **Status note (Experimental Gate 0, 2026-10-13).** "Lambda 3->5 (3.8-5.4) is pre-asymptotic" is wrong: it was a decoder artefact (`docs/experimental_gate0/decoder_correction.md`). The CNOT cost, the 77 K phase-flip result and the E1 ratio here are superseded or refuted by Phase IV (`configs/registry/claims.yaml`: P3-CNOT-COST, P3-77K-PHASEFLIP, P3-E1-RATIO). The original text below is kept.

Date: 2026-10-12.

**Data:**
- `docs/phase3/data/pair_qec.json` (A4);
- `docs/phase3/data/island_lru.json` (B3).

Every channel comes from an explicit model: none is a free efficiency. The [W] tag marks the
one remaining labelled what-if: photon collection beyond today's (Dréau 2013 measured 1x =
20,000 repetitions at 4 %).

## 1. Room temperature: three configurations at matched elapsed time (A4)

**Code.** The three-qubit phase-flip code on three symmetric protected pairs (an X_L-basis
memory, a diagnostic) at 0.5 T. One round consists of two stabilisers. Each stabiliser is:
- two CNOT_e→pair (a selective RF UROT in mS = -1 plus a joint DD CROT);
- a map onto the readout nucleus;
- one readout block, during which every pair is exposed.

**Decoding:** a maximum-likelihood lookup over the full record, with the prepared logical value
(randomised per shot) as the label.

**Configurations:**
- **U:** the best unencoded memory, the measured illuminated 13C (Maurer 2012).
- **P:** the protected pair alone, from the explicit illuminated-storage model plus the 13C bath
  (T2 = 1 s per member, uncorrelated [A]).
- **Q:** QEC.

| site A_zz / A_perp (kHz) | readout repetitions | round (ms) | Q per round | P | U (Maurer, measured) | leading terms in Q |
|---|---|---|---|---|---|---|
| -13.7 / 65.9 | 200 [W] | 2.7 | 0.13 | 0.26 | 6.6e-4 | leakage 0.13 per block; UROT 2.3e-2; CROT T1 1.8e-2 |
| 36.2 / 36.6 | 200 [W] | 3.5 | 3.3e-2 | 3.6e-2 | 8.6e-4 | CROT T1 4.8e-2; UROT 2.3e-2; leakage 1.3e-2 |
| 7.2 / 5.0 | 200 [W] | 5.1 | 5.9e-2 | 9.1e-3 | 1.3e-3 | CROT T1 0.11; UROT 2.3e-2; design 1.1e-2 |
| 7.2 / 5.0 | 2000 [W] | 14.1 | 7.1e-2 | 2.5e-2 | 3.5e-3 | the same, plus leakage 9e-3 |
| 7.2 / 5.0 | 20000 (measured 1x) | 104 | 0.20 | 0.16 | 2.5e-2 | leakage 8.6e-2 per block; bath |

The table shows representative sites; all are in `pair_qec.json`. Statistical upper bounds
(Wilson, 80k test shots) are within 2 % of the values.

**Readout leakage dominates at large A_perp** (65.9 kHz: 0.13 per block).

**A labelled what-if: perfect, free leakage flags** (`leak_flags`) improve Q by only 7-35 %. The
gate T1 costs dominate.

**Findings [N]:**
1. **Q > P > U for every site and every readout length at 300 K.** QEC on protected pairs is
   worse than the pair alone, and the pair alone is worse than Maurer's weakly coupled memory.
2. **The binding term is the room-temperature electron T1**, acting during gates: CROT 100-1300
   us (2-11 % jumps) and UROT 254 us (2.3 %). Readout leakage binds only at large A_perp.
3. **The joint requirement after the protected-pair overhead** (temperature scan with T1 from
   the Cambria fit; readout leakage kept at its 300 K value):

| site | 300 K | 200 K | 150 K | 120 K | 100 K | 77 K | U (best unencoded) |
|---|---|---|---|---|---|---|---|
| 6.0 / 10.9 (lowest coherent error) | 4.0e-2 | 5.7e-3 | 2.0e-3 | 1.4e-3 | 1.24e-3 | **1.20e-3** | 1.11e-3 |
| 7.2 / 5.0 (lowest leakage) | 5.9e-2 | 1.2e-2 | 5.7e-3 | 4.6e-3 | 4.3e-3 | 4.1e-3 | 1.26e-3 |
| -13.7 / 65.9 (fastest gates) | 0.13 | 0.11 | 0.11 | 0.11 | 0.11 | 0.11 | 6.6e-4 |

These are Q per round at 200 repetitions [W]. The 6.0 / 10.9 site is within 10 % of U at 77 K.
At 77 K it beats U only if the readout leakage per block is ≤ 3.1e-4, 4x below the 0.5 T
prediction, which roughly matches the 1/B^2 gain of moving to 1 T (`e1_protocol.json`).

**Answer to Q3 ([[5,1,3]]).** [[5,1,3]] on protected pairs needs controlled-Z_L, which needs dA
in mS = -1. The exposure lower bound per round (8 checks; no other error included) is
`pair_qec.json`:

| | dA = 0.3 kHz | 1 kHz | 3 kHz |
|---|---|---|---|
| 300 K | 0.68 | 0.31 | 0.12 |
| 200 K | 0.21 | 0.070 | 0.024 |
| 100 K | 4.5e-3 | 1.35e-3 | 4.5e-4 (but dA = 3 kHz removes the protection: (dA/A)^2 ~ 0.25) |

A physically implementable [[5,1,3]] cycle does not beat the best unencoded memory at any
temperature studied without a protection-compatible Z_L coupling. None was found.

**Distance scaling.** It is not claimed: one star register has no distance family. Scalable QEC
would need inter-register links (photonic or dipolar), with an error per link ≲ the per-round
logical error of a register (~1e-3) at a rate ≥ 1 / t_round (~1 kHz). The best room-temperature
NV-NV link in the evidence is a 0.67-fidelity dipolar pair at 25 nm with a 2 % pair yield
(Dolde 2013; `nv.pair.*`). Remote optical entanglement is cryogenic only (`nv.remote_*`).

## 2. The 5 K island with the explicit leakage-repair operation (B3)

`island_lru.json`; see `nc60_leakage_repair.md` for the operation itself.

Summary of `nc60_leakage_repair.md` §3:
- **Without leakage removal:** Lambda 0.92 (5→7) and 0.48 (7→9); 17 % of molecules leaked in
  steady state. FAIL.
- **With the explicit dipolar-flag repair every 1-2 rounds:** Lambda 1.90-1.96 (5→7) and
  1.81-2.00 (7→9); eps_L(9) ≈ 1.1e-3 per round with 468-613 us rounds.
- **The repair helps far more than it hurts:** PASS on the "remove leakage without losing
  fidelity" criterion. The leaked fraction falls to 5e-4 to 8e-4.
- **Larger exclusion radii** (35, 50 nm) lengthen the round (465-1485 us) without raising
  Lambda.
- **Status: CONDITIONAL** on H1-H9, the repair's physical assumptions and the Pauli-twirl
  approximation.
- **Distances 3, 5, 7, 9 are all reported.** Lambda 3→5 (3.8-5.4) is pre-asymptotic, as
  in Phase II.
