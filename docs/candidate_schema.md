# Candidate schema

`alphaqchip.core.models.Candidate` (schema version `0.1`). The original
specification listed a flat set of fields; a flat record cannot describe a
hybrid (two different spins, two T2 values), so fields live on graph elements.
Evaluation *outputs* are not part of the candidate; they are in
`CandidateEvaluation.outputs` (keys below).

## Mapping from the specification

| specification field | location |
|---|---|
| id, architecture_family, description, parent_candidates | `Candidate.id`, `.family`, `.description`, `.parent_candidates` (+ `builder`, `builder_params` = genotype) |
| temperature, magnetic field, electric field, pressure, environment | `Candidate.conditions` (`OperatingConditions`) |
| composition, isotopes, host, defect, charge state, molecular structure, linker, substrate | `Candidate.materials[key]` (`MoleculeSpec`, `EndohedralFullereneSpec`, `CrystalHostSpec`, `PointDefectSpec`, `PhotonicElementSpec`, `ElectronicElementSpec`, `SuperconductingCircuitSpec`, `SemiconductorDeviceSpec`) |
| spin_S, nuclear_spin_I, g tensor, ZFS, clock transition | `Component.spin` (`SpinProperties`) |
| hyperfine tensor, coupling J | `Coupling.strength` / `Coupling.tensor` |
| T1, T2*, T2 Hahn, T2 DD, T1ρ | `Component.coherence` (+ reference temperature, toy scaling hooks) |
| t_1q, fidelity_1q, t_2q, fidelity_2q | `Operation` (explicit) or outputs `op.<name>.duration`/`op.<name>.error` |
| initialisation mechanism/fidelity/latency | `Operation(kind=initialization)` |
| readout mechanism/fidelity/latency/QND | `Operation(kind=readout)` (`single_shot`, `qnd`, `photon_counting`) |
| leakage, crosstalk, correlated error | `Operation.leakage/crosstalk`, `Candidate.error_budget` |
| spacing, footprint, connectivity, wiring/photonics | `Candidate.integration` |
| synthesis/placement/device yield, process complexity | `Candidate.manufacturing` (+ Gaussian placement model) |
| material/fabrication/control/cooling cost, total | inputs in `Candidate.cost_inputs`; cooling from `configs/cost`; totals are outputs |
| physical error model, logical error rate, code, distance, qubits per logical | `Candidate.qec` (code, distance) + outputs `noise.*`, `qec.*` |
| scaling: addressing, crosstalk range, tiles/modules/interconnect, calibration (requirement 2026-10-04) | `Candidate.scaling` (`ScalingSpec`; `docs/scalability.md`) + outputs `scale.*`, `scaling.*` |
| uncertainty: mean, variance/CI, source | on every `Estimate` (`statistic('mean'|'p16'|...)`, `std()`, `interval()`, `uncertainty.source`) |
| provenance | on every `Estimate.provenance`; run-level in `run_record.json` |

## Estimate shorthand (data files)

```yaml
T2_hahn: "50 us x/ 3"          # lognormal, median 50 us, geometric sd 3
g_iso: "2.0036 +- 0.0005"      # normal
distance: "1.5 nm [1.2, 1.8]"  # uniform
error: "1e-3 log[1e-4, 1e-2]"  # log-uniform
magnetic_field: "0.35 T exact" # exact
temperature: "300 K"           # explicitly unknown uncertainty (flagged)
hyperfine: {value: 22, unit: MHz, std: 1, source: literature, reference: "Author et al., Journal (Year)"}
```

The file-level `provenance:` block is the default for shorthand values.

## Output keys (toy pipeline)

| prefix | examples |
|---|---|
| `thermal.` | `coldest_stage_temperature`, `max_temperature_excess` |
| `cell.` | `readout_single_shot`, `readout_qnd`, `min_demonstration_rank` |
| `consistency.` | `max_T2_over_2T1` |
| `architecture.` | `platform_count` (platforms sharing the cell functions; 2+ = heterogeneous), `fabricated_parts` (1 + `Candidate.parts`) |
| `comp.<id>.` | `larmor_frequency`, `qubit_frequency`, `thermal_polarization`, `T1`, `T2_hahn`, `T2_eff`, `stage_temperature`; nuclei with a hyperfine partner: `T2_hyperfine_limit` |
| `coupling.<id>.` | `strength`, `entanglement_rate`, `link_fidelity` |
| `op.<name>.` | `duration`, `error`, `leakage`, `erasure_fraction` |
| `noise.` | `p_1q`, `p_2q`, `p_meas`, `p_reset`, `p_idle`, `p_leak`, `p_eff`, `t_round`, `contribution.*` |
| `metric.` | `Q_2q`, `J_over_Gamma2`, `T2_over_t1q`, `T2_over_t2q`, `T2_memory_over_round` |
| `qec.circuit.` (`physics=circuit`) | `threshold_scale`, `threshold`, `prefactor`, `logical_error_d3` / `d5` / `d7` (see `docs/qec.md`) |
| `qec.` | `code_distance`, `logical_error_per_round`, `logical_error_per_second`, `logical_cycle_time`, `required_distance`, `cells_per_logical_qubit`, `below_threshold_probability` |
| `cost.` | `total_per_logical_qubit`, `power_per_logical_qubit`, `area_per_logical_qubit`, `manufacturing_complexity`, `cell_yield`, `cells_fabricated`, `hardware_per_cell`, `fixed_power`, `heat_load_per_cell` |
| `scale.physical.<N>.` / `scale.logical.<L>.` / `scale.ref.` | `control_channels`, `readout_channels`, `crosstalk_error`, `calibration_parameters`, `power`, `area`, `array_yield`, `modules`, `interconnect_links`, `total_cost`, `p_eff`; logical also `code_distance`, `physical_qubits_per_logical`, `cost_per_logical_qubit`, margins |
| `scale.` / `scaling.` | `credible_path`, `check.<name>`, `max_resource_exponent`; `<sweep>.<quantity>.exponent` |

An example serialized candidate is in `data/examples/candidate_15n_c60_toy.json`.

Heterogeneous cells (`docs/heterogeneous.md`) list further fabricated parts in
`Candidate.parts` (`PartSpec`: name, `manufacturing`, `cost_inputs`). Cell
yields multiply over the top-level blocks and the parts; per-cell and fixed
costs and powers add. `Candidate.role_platforms()` names the platform behind
each quantum function, and `Candidate.cell_platforms()` lists the platforms
inside the cell.
