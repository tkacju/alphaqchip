# Circuit-level error correction

AlphaQChip estimates the logical qubit of every design with a rotated
surface-code memory. Two laws turn a design's noise into a logical error rate:

- **Toy (default, fast).** All error rates are collapsed into one effective rate
  `p_eff` with fixed weights, and judged by
  p_L = 0.1 (p_eff / 0.01)^((d+1)/2): one threshold (1 %) for every noise mix.
- **Circuit level (`physics=circuit`).** Stim samples the actual syndrome
  extraction circuit with the design's own per-operation error rates and
  PyMatching decodes it (minimum-weight perfect matching). Every design gets
  its own threshold and prefactor. This is fidelity class F5 for the QEC step.
  Its results are only as good as the noise model fed in, so toy inputs keep
  the outputs toy.

```bash
pip install -e ".[qec]"                                     # Stim + PyMatching
alphaqchip evaluate architecture=diamond/nv_literature physics=circuit
alphaqchip search search=toy_heterogeneous physics=circuit search.workers=8
python scripts/circuit_qec_comparison.py                    # toy vs circuit for key designs
```

## Noise model

The cell-noise stage composes each design's cell sequences, including swaps,
transfers and readout mappings, into per-operation error rates. The circuit
stage takes their Monte Carlo medians:

| circuit location | channel | from |
|---|---|---|
| after each single-qubit gate (H) | DEPOLARIZE1(3r/2) | `noise.p_1q` (average infidelity r) |
| after each CNOT | DEPOLARIZE2(5r/4) | `noise.p_2q` + `noise.p_leak` |
| data qubits, start of each round | DEPOLARIZE1(p) | `noise.p_idle` combined with `noise.p_crosstalk` |
| before each measurement | X flip | `noise.p_meas` |
| after each reset | X flip | `noise.p_reset` |

Stim's generator places the idle, measurement and reset noise in the
`surface_code:rotated_memory_z` circuit. The gate noise is inserted
separately after every gate (`qec.stim_adapter.add_gate_noise`), so 1q and
2q rates are distinct; Stim's own generator applies one rate to both. The
circuit runs d rounds.

## Calibration per design

Simulating every Monte Carlo sample is infeasible, so `qec.calibration`
simulates the design's noise *mix* at several overall strengths s (every
rate times s), at d = 3 and 5:

1. **Bracket the threshold.** Below threshold the larger code has the lower
   logical error per round, above it not. A memory whose per-shot error is
   ≥ 0.4 counts as scrambled (above threshold): close to 0.5 the per-round
   value is dominated by shot noise and carries no ordering information.
2. **Fit the law below threshold.** Points at 0.25 and 0.5 of the crossing,
   plus the resolved bracket points, are fitted with
   p_L = A (p / p_th)^((d+1)/2) in units of the design's p_eff. That law
   replaces the toy law in the surface-code and scaling stages, so the
   samples keep their spread through p_eff.
3. **Simulate the design point.** The design's own median noise is simulated
   at d = 3, 5 and 7.

Shots are adaptive: sampling stops after 200 logical errors or 100,000 shots.
Calibrations are cached by the noise mix, so a typical design costs one to two
seconds and an identical one nothing.

## Outputs

| key | meaning |
|---|---|
| `qec.circuit.threshold_scale` | p_th / p_eff. Above 1 the design is below threshold by that factor; below 1 every error rate must shrink by that factor |
| `qec.circuit.threshold`, `qec.circuit.prefactor` | the fitted law (p_eff units) |
| `qec.circuit.logical_error_d3/d5/d7` | simulated logical error per round at the design's median noise; 0.5 when scrambled |
| `qec.logical_error_per_round`, `qec.required_distance`, `qec.p_eff_over_threshold`, `scale.*` | computed with the calibrated law when the stage ran (the provenance notes say which law) |

The stage diagnostics list every simulated point with its shots, errors and
95 % interval, and the crossing bracket.

## Validation

`tests/unit/test_qec_circuit.py` checks the following:
- Uniform circuit noise p on every location has its threshold just below 1 %:
  the crossing is at p = 0.0099 and the fitted law gives p_th = 0.0084. This
  is consistent with the commonly quoted 0.5-1 % for MWPM on the rotated
  surface code with circuit-level depolarising noise.
- Below threshold the logical error falls with distance: 4.9e-3, 2.4e-3 and
  1.0e-3 per round at d = 3, 5, 7 for p = 0.004.
- Far above threshold the memory is reported as scrambled.
- Every gate gets its channel.
- Calibrations are cached.
- The pipeline uses the calibrated law.
- The stage skips cleanly without Stim.

With the stage off, the toy pipeline's outputs are bit-identical to before.

## Toy law versus circuit level (2026-10-06)

All inputs are toy except `diamond/nv_literature`
(`scripts/circuit_qec_comparison.py`).

| design | toy p_eff / 1 % | circuit-level threshold scale | fitted p_th / A |
|---|---|---|---|
| NV, literature values | 21.7 above | 0.038: errors must shrink 26× | 0.0082 / 0.028 |
| NV, toy seed | 13.6 above | 0.092 (10.9×) | 0.0124 / 0.055 |
| SiC V_Si, toy | 26.9 above | 0.036 (28×) | 0.0096 / 0.029 |
| 15N@C60, toy | 15.5 above | 0.105 (9.5×) | 0.0162 / 0.086 |
| molecular spin, toy | 22.9 above | 0.062 (16×) | 0.0141 / 0.073 |
| fullerene + SiC hybrid, toy | 10 above | 0.144 (6.9×) | 0.0144 / 0.065 |
| heterogeneous: diamond + fullerene readout, toy | 4.2 above | 0.325 (3.1×) | 0.0136 / 0.049 |
| superconducting transmon reference (cryogenic) | 1.9 below | **2.5 below**; d = 31 for 1e-6 | 0.0132 / 0.043 |

- **Thresholds differ by mix.** The thresholds of the noise mixes span 0.8 to
  1.6 % in p_eff units, and the prefactors 0.03 to 0.09 instead of 0.1, so
  the toy collapse misjudges designs by up to about 2×. Rankings change: the
  toy law put the literature NV closer to threshold than the toy molecular
  spin; at circuit level it is the other way round.
- **No room-temperature design is below threshold** in either law.
- **Saturated rates.** Several designs have a saturated idle, measurement or
  reset error at their design point (flagged). Scaling a saturated rate
  understates the improvement they need.

**Search at circuit level.** The heterogeneous role search ran with
`physics=circuit`: 2,490 designs on 8 workers in about 20 minutes.
- Nearest to threshold: heterogeneous 1.5×, homogeneous 5.8×. The toy law
  gave 3.5× and 10.2× (`docs/heterogeneous.md`).
- The leading designs are dominated by measurement and reset errors, which
  the code tolerates better than the toy weights assumed.

## Limitations

- **Memory only:** rotated surface-code memory in the Z basis. No logical
  gates, lattice surgery or magic states; one decoder (MWPM, no correlated
  decoding).
- **Effective rates:** the cell-level rates are effective numbers. The order
  and timing of a design's own pulse sequence is not compiled into the
  circuit, and ancilla idling is not modelled separately.
- **Simplified channels:** leakage is folded into Pauli noise; erasures are
  treated as Pauli errors; correlated multi-qubit errors are not in the
  circuit (flagged when present).
- **Median-based calibration:** the law is calibrated at the median noise mix.
  Samples differ through p_eff, not through their own mix.

## Next

- Logical operations: lattice surgery, magic-state factories.
- Erasure and leakage-aware circuits.
- Code families beyond the rotated surface code: XZZX for biased noise,
  qLDPC.
- Compiling each architecture's cell sequence into the syndrome circuit.
