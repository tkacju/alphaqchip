# Physics contracts

What each number means, which relations are real, which are toy, and the
conventions every new evaluator must follow.

## Conventions

* **Frequencies are cycles per second (Hz).** Never store angular frequency;
  the unit layer rejects `rad`, `cycle`, `turn` and `deg` tokens because pint
  would silently convert `rad/s` to `Hz` with the wrong 2π. Hamiltonians are
  H/h in Hz; a coupling J in Hz gives a CZ in t = 1/(2|J|).
* **Gate errors are average gate infidelities.** Readout errors are assignment
  errors; initialisation errors are preparation errors; idle errors are total
  Pauli error probabilities per QEC round.
* **Nominal values:** mean (normal), median (lognormal, empirical), nominal
  point (uniform), value (exact). Use lognormal for quantities spanning orders
  of magnitude (T2, costs, error rates).
* **Explicit beats derived:** if an operation states `error`/`duration`, the
  evaluator uses it (except thermal initialisation, which always follows
  Boltzmann statistics).
* **Temperature:** `conditions.temperature` is the operating (scenario)
  temperature; components on their own stage (`thermal_stage`, e.g. SNSPDs,
  transmons) keep it. Hard constraint `no_cryogenics`: every stage ≥ 250 K
  (thermoelectric cooling allowed). Use 295 K for strictly ambient operation.

## Real relations used by the toy pipeline (verified in tests)

| relation | module |
|---|---|
| thermal polarisation P = tanh(hf / 2kT); preparation error (1−P)/2 | `device.initialization` |
| point-dipole e–e coupling (μ0/4π) g1 g2 μB² (1−3cos²θ)/(h r³) ≈ 52 MHz at 1 nm | `spin.tensors` |
| Pauli-twirled amplitude + phase damping; T2 ≤ 2 T1 | `spin.noise`, `spin.coherence` |
| coherence-limited average infidelity (independent qubits, r = d/(d+1)·p) | `control.gates` |
| depolarising parameter for Stim (3r/2, 5r/4) | `control.gates` |
| Poisson threshold readout, repetitive (summed-count) readout | `device.readout` |
| Gaussian placement yield erf(tol·pitch / (√2 σ)) | `cost.manufacturing` |
| Carnot minimum work Q (T_hot − T_cold)/T_cold | `cost.device_cost` |
| rotated surface code: 2d² − 1 qubits per logical memory | `qec.logical_qubit` |
| spin operators, Zeeman/hyperfine/ZFS/dipolar Hamiltonians (exact linear algebra) | `spin.hamiltonian` |
| ZBL universal screened-Coulomb potential | `atomistics.short_range` |
| nuclear spins, γ, natural abundances (IUPAC tables) | `materials.isotopes` |
| random telegraph (Kubo–Anderson) dephasing: C(t) = e^(−wt)[cosh st + (w/s) sinh st], s = √(w² − Δ²); rate w − √(w² − Δ²) (→ Δ²/2w) or w for Δ ≥ w | `spin.coherence` |
| nuclear dephasing by electron spin flips: Δ = πA, w = 1/(2 T1,e), so the limit is 2 T1,e for πA ≫ w and 1/((πA)² T1,e) when narrowed; added to every nuclear T2 | `spin.coherence`, `toy.spin_physics` |
| Orbach spin-lattice relaxation 1/T1 ∝ 1/(exp(Δ/kT) − 1), anchored at a measured T1 (`temperature_scaling: {process: orbach}`); Δ is measured (N@C60: 32 meV) | `spin.coherence.t1_orbach` |
| nuclear-spin-bath-limited Hahn-echo T2 from a database crystal structure and isotope fractions: cluster-correlation expansion (PyCCE, order 2, point-dipole couplings), validated on NV in diamond | `spin.cce`, `scripts/cce_t2.py` |

Physical constants come from `scipy.constants` (CODATA).

Two stages taint an output only when they apply a toy rule:
- **Spin physics:** power-law T1 extrapolation, uncertainty inflation, a
  spin-bath scaling without a computed exponent, and the Zeeman approximation
  of a large ZFS.
- **Gates:** the duration factor of hyperfine-selective pulses.

Outputs computed with the exact relations above carry the provenance of their
inputs, so a sourced T1 stays sourced (tested). The dossier (`docs/dossier.md`)
reads these provenances back per aspect.

## Toy rules (placeholders - replace before drawing conclusions)

| rule | where | replacement |
|---|---|---|
| errors along a cell sequence compose as 1 − Π(1 − e) and durations add | `toy.cell_noise` | compiled syndrome circuits per architecture; control optimisation (GRAPE) |
| QEC round = reset + 2·t_1q + 4·t_2q + measurement (sequential) | `toy.cell_noise` | architecture-specific schedules with parallelism |
| effective error p_eff = weighted sum of circuit errors (weights sum to 1) | `qec.noise_model` | Stim + PyMatching on the full circuit noise model |
| p_L = 0.1 (p_eff / 0.01)^((d+1)/2), capped at 0.5 | `qec.logical_qubit` | `physics=circuit`: the law is fitted per design to Stim + PyMatching simulations of its noise mix (`docs/qec.md`); next: code-specific models (XZZX, fusion-based, qLDPC) |
| T1 ∝ T^−n extrapolation; uncertainty inflation without a model | `toy.spin_physics` | the Orbach law with a measured gap (done for N@C60); first-principles spin-phonon models (F2–F5) |
| spin-bath scaling Γ2 = Γ2,ref [(1−f) + f (c/c_ref)^α] with a default α | `toy.spin_physics` | not toy when f and α come from CCE (`exponent_source`; done for NV and 15N@C60) |
| telegraph dephasing uses an electron spin 1/2 at high temperature; S > 1/2 approximated by adjacent levels; electron jumps driven by ancilla resets and readouts during a QEC round are not included | `toy.spin_physics` | master-equation or Monte Carlo of the full e–n register under the cell's pulse sequence |
| leakage folded into depolarising noise; erasures down-weighted | `toy.cell_noise` | leakage-aware / erasure-aware decoding |
| cooling classes, costs, power, complexity score | `configs/cost/toy.yaml`, `toy.cost` | sourced engineering cost models |
| electron–nuclear CNOT duration = factor / |A| | `toy.gates` | optimal-control pulses |
| scale-out roll-up: crosstalk in quadrature, link-error share, idle ∝ round time, shared-line faults, spares, calibration counts, per-channel costs | `toy.scaling`, `configs/scaling/toy.yaml` | see `docs/scalability.md` |

## Feasibility policy

* Constraint groups (`configs/common/targets.yaml`): *operating* (every
  thermal stage ≥ 250 K, component temperature limits, T2 ≤ 2 T1 at nominal
  values, single-shot readout), *logical* (effective error below threshold,
  logical error ≤ 10⁻⁶ per round at the candidate's distance) and
  *scalability* (credible path at the reference scale, `docs/scalability.md`).
  The isolated-qubit target uses operating; the logical-qubit target
  operating + logical; the scalable-architecture target (default) operating +
  scalability.
* Each constraint is reported on its median; **feasibility** additionally
  requires the joint chance constraint P(all hard constraints hold in the same
  Monte Carlo draw) ≥ `feasibility_probability` (0.84). The probability is an
  output (`feasibility.probability`) and a column in every result table.
* Soft constraints (QND readout, demonstrated capabilities, power budget) are
  reported only.

## Diagnostic metrics (not quality scores)

Configured in `physics.metrics`; definitions in `spin.coherence.COHERENCE_METRICS`:

* `Q_2q = T2_eff(ancilla) / t_2q`
* `J_over_Gamma2 = |J| · T2` (J in Hz, Γ2 = 1/T2: coupling cycles per T2)
* `T2_over_t1q`, `T2_over_t2q`, `T2_memory_over_round`

`noise.contribution.*` decompose the toy p_eff; the report names the
dominant contribution so bottlenecks are visible.

## Data honesty rules

* Seed files declare `provenance: {source_type: toy}`; any value with a real
  origin must say `source: literature` (reference mandatory) or
  `source: heuristic` with its derivation in `notes`.
* Ensemble vs. single-system: provenance carries `measurement_basis`. QEC needs
  single-shot readout of single systems (`single_shot_readout` constraint).
* Unknown uncertainty is allowed but flagged; set
  `sampling.unknown_uncertainty_gsd` to sample it as a wide lognormal.
* Search variables marked "requirement exploration" set *target* values; their
  provenance is `design_choice`, and the report lists their ranges on the
  feasible front so they are never mistaken for achieved properties.
