# Room-temperature program: models, solvers and their validation

Deliverables 2 (simulator modules) and 3 (benchmarks). Each number below comes from
`results/rt_program/validation.json`, which `scripts/rt_validation.py` regenerates, or from the
unit tests in `tests/unit/test_rt_nv.py` and `test_registers.py`.

## Modules

| module | content | independent check |
|---|---|---|
| `alphaqchip.evidence` + `configs/evidence/*.yaml` | 64 provenance-tracked records; values usable only if measured/transferred/computed and read in the full text | schema validator; tests refuse abstract-only values |
| `spin.registers` | lab-frame Hamiltonians, H = H_Z + H_ZFS + H_hf + H_nuc + H_dip: NV (S = 1, ¹⁴N/¹⁵N with quadrupole, ¹³C tensors), divacancy/PL6 (S = 1, ²⁹Si/¹³C), N@C₆₀ (S = 3/2, ¹⁴N/¹⁵N, static splitting) | published spectra (below) |
| `spin.nv_dd_gates` | exact per-branch nuclear propagators under ideal CPMG; CROT design with an AWG timing grid; spectator crosstalk; mS = +1 leakage error; lattice registers (point dipole beyond 0.7 nm) | QuTiP full S = 1 ⊗ ¹³C evolution |
| `spin.nv_photophysics` | 5-level optical cycle (Robledo 2011 rates); exact characteristic function of the readout dwell phase; Gillespie Monte Carlo | Monte Carlo; Unden 2016 |
| `spin.nv_relaxation` | Ω(T), γ(T) from the Cambria 2023 fit (Eqs. 4–5, Tables S1–S2) | Jarmola 2012 T1 |
| `qec.nv_rt_register` | star-register memories ([[5,1,3]], phase-flip, surface d = 3/5): per-shot sampling of initialisation leakage, T1 jumps (Ω, γ), 0↔−1 flips, DD dephasing, Gaussian readout back-action, gate crosstalk; noisy encoding; maximum-likelihood lookup decoding over records or matching on detectors | noiseless circuits; state-vector trajectories; QuTiP Lindblad |
| `qec.statevector` | batched state-vector trajectories with coherent rotations (no Pauli twirl) | twirled trajectories against Stim |
| `verification` | applies the pre-registered gate `configs/verification/gate_v1.yaml` | unit test on a failing design |

## Benchmarks

| # | benchmark | reference | model | agreement |
|---|---|---|---|---|
| 1 | DD branch propagators, 777 units, 0.62 T | QuTiP full S = 1 ⊗ ¹³C | numpy 2×2 branches | infidelity 2.6e-14 (mS = 0), 1.9e-13 (mS = −1) |
| 2 | spectator ¹³C (10 kHz) error during DD with electron T1 (Ω, γ) | QuTiP Liouvillian, all six jump operators | event model (+1 sojourns only) | 5.28e-3 vs 5.45e-3 (0.12 ms); 1.91e-2 vs 1.89e-2 (0.47 ms); 7.21e-2 vs 7.15e-2 (1.87 ms) |
| 3 | [[5,1,3]] X memory, bound, 10 kHz | coherent state-vector trajectories | Stim with twirled correlated channel | R = 1: 0.0892 vs 0.0886; R = 2: 0.1454 vs 0.1491 (within 3σ) |
| 3b | same, initialisation leakage 0.08 | coherent | twirled | 0.2158 vs 0.2069. **Twirling underestimates by ~4 % (3.5σ)**: coherent rotations from +1 events add up. |
| 4 | readout back-action: ~0.95 coherence of a 50 kHz ¹³C after > 20 resets | Unden et al. 2016 | exact rate model | 0.980 (10/µs), 0.995 (50/µs), 0.9987 (200/µs); never below 0.976 at any pumping rate. **The model is a lower bound: it misses at least half of the measured loss**, and ~10× at 50/µs. Charge cycling (NV⁰) and excited-state hyperfine differences are not in the model. |
| 5 | ¹³C T2* in the dark, A_par = 2.66 kHz | Maurer 2012: 8.2 ± 1.3 ms | first electron jump out of the current state, 1/(2Ω) | 9.0 ms (within 1σ) |
| 6 | one optical reset, coherence | Gillespie Monte Carlo (40,000 trajectories) | analytic | 0.999765 vs 0.999763 |
| 7 | T1 at 295 K | Jarmola 2012: 6 ms | Cambria fit | 5.71 ms |
| 8 | ¹⁴N lines of NV at 0.62 T | Waldherr 2014: 2.16 MHz splitting | `nv_register` | 2.16 ± 0.07 MHz (test) |
| 9 | N@C₆₀ lines | Morton 2006: degenerate up to second-order hyperfine | `nc60_register` | two manifolds 22 MHz apart, each spread A²/ν (test) |
| 10 | PL6 lines | D ± γB | `divacancy_register` | exact (test) |
| 11 | point-dipole tensor | analytic | `point_dipole_tensor` | magnitude, sign, trace 0 (test) |
| 12 | noiseless memories | — | Stim / FlipSimulator | 0 logical errors ([[5,1,3]], surface d = 3) |
| 14 | N@C₆₀–C₉H₈O ENDOR lines and satellite span | Chen et al. 2026 preprint: 6.8, 9.0, 22.8, 24.9 MHz; 22 G | `nc60_register` with the paper's g, A, D, E | 6.8, 9.0, 22.7, 24.9 MHz; 22.7 G (24.4 G along the other in-plane axis) (test) |
| 13 | first-resonance CROT time | weak-coupling limit π/(4A⊥) | exact propagators | 0.78–0.80/A⊥ at 0.05–0.16 T; up to 1.28/A⊥ at 0.62 T |

**What the benchmarks mean for the results:**
- **Benchmarks 2 and 5** check the central mechanism, electron T1 events dephasing the nuclear
  data, against a full Lindblad solution and against an experiment.
- **Benchmarks 3b and 4** are optimistic biases of the model. Correcting either makes every room-
  temperature NV result worse, so the go/no-go is not sensitive to them in the direction of a
  false "go".

## Statistics

- Every logical error is a binomial estimate on ≥ 100,000 independent test shots (gate v1),
  with Wilson 95 % intervals.
- Decoders are trained on separate seeds. The fraction of unseen test patterns is reported (0
  in the scored runs).
- Per-round errors come from 1 − 2ε(R) = (1 − 2ε₀)(1 − 2ε_r)^R over R = 1–3. Points ≥ 0.45 are
  dropped, and fewer than two usable points flag the memory as saturated.
- Seeds are fixed (20261011 and offsets) and recorded in every result file. The environment
  (Python, numpy, scipy, stim, pymatching, qutip, commit) is written into `nv_slice.json`.
