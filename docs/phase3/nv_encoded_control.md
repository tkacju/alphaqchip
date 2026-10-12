# Encoded control of protected 13C pairs in an NV register (Phase III, A2)

Date: 2026-10-12.

**Code:** `alphaqchip.phase3.pair_control`:
- the exact unitary of the 3-level electron x nuclei;
- finite MW pulses with amplitude and detuning errors on a timing grid;
- XY8 / CPMG phase cycling;
- RF rotations in the RF rotating frame;
- T1 event model.

**Data:** `docs/phase3/data/pair_gates.json`.

**Tags:** [D] derived, [N] numerical, [A] assumption, [M] measured.

## 1. What the protected subspace allows and forbids

**Logical operators.** For the code space {|01>, |10>} of a pair (a, b), X_L = X_a X_b and
Z_L = Z_a (= -Z_b in the code space).

| operation | needs | symmetric pair (one C3v orbit) | accidental pair (equal A_zz, contrasting A_perp) |
|---|---|---|---|
| X_L (pi) | flip both members | one global RF pi at the mS = 0 Larmor frequency (fast, tens of us) [D] | the same |
| X_L (theta), general angle | a two-body interaction | not available directly [D] | via a decode |
| Z_L (theta) | a differential coupling | needs symmetry breaking: dA in mS = -1 (field tilt), with time 1/(2 dA) [D] | dA ~0.1-1 kHz: 0.5-5 ms in mS = -1 [D] |
| controlled-X_L (electron) | CX_a CX_b = CROT_pair + UROT_pair | one joint DD CROT (both members share the resonance) + one RF pi/2 at the pair's mS = -1 line [N] | two selective CROTs + RF |
| controlled-Z_L (electron) | Z_L coupling | not available without symmetry breaking [D] | 1/(2 dA) in mS = -1 [D] |
| leakage check (Z_a Z_b parity) | a summed coupling | via CNOTs in a rotated frame: the cost of a stabiliser [D] | the same |
| prepare \|+_L> = (\|01> + \|10>)/sqrt2 | \|00> → global pi/2 → parity measurement, keep odd parity (heralded, 50 %) [D] | yes | yes |
| encode an arbitrary input qubit | CNOT a → b | impossible without symmetry breaking [D] | selective CROTs + RF [N] |

**Three algebraic results** fix the gate set [D, checked numerically]:
1. **A CROT-only parity check leaks the code space.** exp(-i pi/4 Z_e (X_a + X_b)) maps
   \|+_L> = (\|++> - \|-->)/sqrt2 to (\|00> + \|11>)/sqrt2. The DFS-preserving controlled-X_L needs
   the unconditional half of each CNOT (UROT).
2. **DD alone cannot make the unconditional transverse rotation.** A scan of 200,000 tau values
   at 0.5 T found no tau with parallel branch axes, a transverse axis and a usable angle per
   unit. UROT therefore needs RF.
3. **Global RF (all 13C at the mS = 0 Larmor frequency) is fast but not selective.** A UROT
   applied to a non-support pair takes it out of the code space. Pair selectivity needs RF at
   the pair's mS = -1 frequency (shifted by A_zz), with the electron parked in -1.

## 2. Executable sequences

**One controlled-X_L on pair P** (DFS-preserving):
1. **Electron to mS = -1** (MW pi), then a **selective RF pi/2 on P** at f(-1) = \|gamma B - A_zz\|
   (Gaussian envelope).
2. **Electron back to 0** (MW pi), then electron Y/2.
3. **Joint DD CROT on P**: XY8 at P's resonance tau_k, N units. Both members rotate by ±pi/2
   about axes set by their azimuths; the azimuth difference is a fixed logical frame.
4. **Electron Y/2.** The electron now carries X_L of P.

**Phase-flip stabiliser X_L1 X_L2:** steps 1-3 for P1 and P2, then a map onto the readout
nucleus (2 x 50 us) and the repetitive readout block.

**Heralded preparation of \|+_L>:** polarise both members (electron-mediated, \|00>), apply a
global RF pi/2, then a parity check, keeping odd parity.

**Storage:** the pair stays in the code space during every readout block (protected against
A_zz noise, exposed to A_perp leakage: `protected_pair_physics.md` §4).

**Repeated rounds:** the deterministic phases (azimuth frames, the H_nn flip-flop, the mS = -1
parking) are tracked as logical frames.

## 3. Gate costs at 0.5 T and 1.0 T (representative symmetric pairs, with a second data pair as spectators)

**Hardware model:**
- MW Rabi 30 / 100 MHz;
- 1 % amplitude drift;
- 0 / 100 / 300 kHz quasi-static electron detuning;
- timing grid of 100 ps at 0.5 T and 25 ps at 1.0 T. A 1 ns grid fails above ~0.3 T: the
  resonance tau is 23-47 ns and must be set to ~0.1 ns.

| site A_zz / A_perp (kHz) | CROT time at 0.5 T (us) | pulses | design error | control error (30 MHz, 1 %, 100 kHz) | T1 jump during the CROT | UROT time (us) | UROT T1 error | CNOT_e→pair total |
|---|---|---|---|---|---|---|---|---|
| -13.7 / 65.9 | 119 | ~550 | 1.3e-3 | 7.0e-4 | 1.8e-2 | 254 | 2.3e-2 | **4.4e-2** |
| 36.2 / 36.6 | 313 | — | 3.0e-3 | 6.9e-4 | 4.8e-2 | 254 | 2.3e-2 | 7.5e-2 |
| 6.0 / 10.9 | 566 | — | 2.3e-4 | 6.1e-4 | 8.4e-2 | 254 | 2.3e-2 | 0.11 |
| 7.2 / 5.0 | 723 | — | 1.0e-2 | 5.6e-4 | 0.11 | 254 | 2.3e-2 | 0.14 |

All ten representative sites are in `pair_gates.json`.

**At 1.0 T** (25 ps grid) the CROTs take 96-1608 us and the CNOT totals are 4.4e-2 to 0.31. With
100 MHz drive the control errors fall to ~1e-5-5e-4. Control is not the limit.

**The UROT** at 254 us is the fastest Gaussian RF pulse whose crosstalk on a data pair 8 kHz away
is ≤ 1e-3 (2 kHz Rabi). At 4 kHz the crosstalk is 0.11.

**Where the time goes [N]:**
- the CROT time is set by A_perp and by the need to leave the other pair idle;
- the UROT time is set by the A_zz separation between pairs;
- in both, the electron's room-temperature T1 (5.4 ms; jump rates 2.5 Omega in superposition,
  3 Omega from -1) turns the time into error.

Control errors (finite pulses, drift, detuning) are 1e-5 to 3e-3.

## 4. Optimal control, hardware limits and the tradeoff

**Optimal control.** Each gate is a parameterised design (DD order k, tau on the AWG grid, N,
phase cycling; Gaussian RF amplitude), optimised against design + spectator + control error.
Unconstrained GRAPE over the ~10^5-10^6 one-nanosecond slices of a 100 us-1 ms gate is
unnecessary. Both limits are speed limits that no pulse shape removes:
- **Selectivity** between frequencies f1 and f2 needs a differential phase of order pi, so
  t ≳ 1 / (2 \|f1 - f2\|).
- **Conditional rotation through A_perp** needs t ≳ (pi/4) / A_perp, the weak-coupling limit
  of the DD resonance [D].

**Hardware:**

| item | value |
|---|---|
| MW at 0.5 T | \|D - gamma_e B\| = 11.1 GHz, Rabi ≥ 30 MHz (B1 ≈ 1 mT) |
| MW at 1.0 T | 25 GHz |
| duty cycle | 10-20 % during CROTs at 30 MHz → MW heating must be managed (sample temperature drift shifts D by -74 kHz/K; tracked or stabilised) |
| AWG | ≥ 10 GS/s (0.5 T) or ≥ 40 GS/s (1 T) |
| RF | 2 kHz Rabi for the UROT: modest power |

**Electric or strain addressing [A, rejected]:**
- 13C has I = 1/2 (no quadrupole), so electric fields act only through the hyperfine Stark
  effect. That is unmeasured for distant 13C and is expected to be ≪ 1 Hz per V/um, far below
  the kHz needed.
- Strain acts on the electron (D, E), not differentially on two equivalent 13C.

There is no fast symmetry-breaking handle.

## 5. The tradeoffs, quantified

| knob | helps | hurts | numbers |
|---|---|---|---|
| dA_zz (protection vs Z_L control) | Z_L time 1/(2 dA) | readout dephasing ∝ dA^2 | dA = 1 kHz: Z_L 0.5 ms (9 % T1 jump at 300 K) |
| A_perp (gates vs readout leakage) | CROT time ∝ 1/A_perp | readout leakage ∝ A_perp^2 | 66 kHz: CROT 119 us but leakage 0.13 per 200-rep block; 5 kHz: leakage 2.7e-4 but CROT 723 us |
| field B | readout leakage ∝ 1/B^2 | DD timing (tau ∝ 1/B), MW frequency | 0.5 T: 100 ps grid; 1 T: 25 ps grid |
| temperature (T1) | every gate error ∝ duration / T1 | cryogenics | ≤ 120 K (T1 ≥ 0.4 s) brings the CROT and UROT T1 errors below 1e-3 |

**Answer to "encode, operate, decode and re-encode without eliminating the gain"** [N]:
- **At 300 K: no.** The best DFS-preserving CNOT costs 4.4 %, against a pair readout loss of
  2.8e-4 (best sites) to 3.4e-3 (median site) per 200-repetition block.
- **At ≤ 120 K: the gate T1 costs fall below 1e-3** (`complete_qec_results.md` §1, the
  temperature scan).
