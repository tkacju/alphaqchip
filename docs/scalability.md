# Scalability

Requirement (2026-10-04): scalability is a first-class optimisation
constraint. A design that is excellent as one logical qubit but has no
credible path to many logical qubits must lose. The optimiser therefore
distinguishes three targets and treats the third as the goal:

| target | question | objectives (primary) | constraint groups |
|---|---|---|---|
| `isolated_qubit` | how good is one cell? | p_eff, p_2q, p_meas, p_reset | operating |
| `logical_qubit` | how good and cheap is one logical qubit? | logical error/round, cost, power, area, complexity per logical qubit | operating, logical |
| `scalable_architecture` (default) | what does a processor of L logical qubits cost, and does it work at all? | physical qubits, cost, power, area per logical qubit at the reference scale; resource scaling exponent; complexity | operating, scalability |

Targets, objectives and constraint groups live in `configs/common/targets.yaml`;
a search picks one with `target:` (`search.target=logical_qubit` on the
command line). Every evaluation also records P(feasible) for each target
(`target_feasibility`), and search/demo reports list the non-dominated designs
per target side by side. Reports never name a single winner.

> Every number from the shipped configuration is **TOY**. The structural
> relations are real; the hardware descriptors and rates of the seeds are
> placeholders. The `toy.scaling` stage is toy-flagged and taints its outputs.

## Hierarchy

```
physical qubit   spins / photonic modes in a cell (physical_qubits)
   ↓
quantum cell     the existing unit cell: gives the code one qubit
   ↓
tile             cells sharing control and readout resources (cells_per_tile)
   ↓
module           die / package: limited by area, external I/O, yield
   ↓
logical qubit    rotated surface code, 2 d^2 - 1 cells
   ↓
processor        L logical qubits + lattice-surgery routing patches
```

## Inputs

Per architecture: `scaling:` in the candidate (`ScalingSpec`, seeds:
`params.scaling` in `configs/architecture/*`):

* `addressing` - control scheme (`individual`, `crossbar`,
  `frequency_multiplexed`, `global`), lines per cell, multiplexing factors,
  readout scheme (`individual`, `frequency_multiplexed`, `imaging`,
  `time_multiplexed`), on-chip I/O demultiplexing, the spatial addressing
  resolution `min_spatial_pitch` (diffraction limit, electrode or via pitch)
  and the spectral slots available per spatial channel;
* `crosstalk` - range (`nearest_neighbour`, `power_law` with exponent,
  `all_to_all`) and the significance level for calibration; its
  nearest-neighbour size is the existing `error_budget.crosstalk` or the
  crosstalk declared on two-qubit gates;
* `module` - tile size, module cell cap and area, external I/O per module,
  interconnect (`none`, `on_chip`, `flip_chip`, `photonic`, `microwave`) with
  link error, wiring pitch and layers, reconfigurability (defective cells
  mapped out);
* `calibration` - parameters per cell, coupling and crosstalk pair.

Global settings and TOY rates (per control line, readout channel, module,
link; calibration time per parameter; shared-line fault rate; power-density
limit; logical-target policy; routing model): `configs/scaling/toy.yaml`.

## What is computed

`toy.scaling` (`alphaqchip.evaluation.scaling_stage`, maths in
`alphaqchip.scaling`) runs after the cell, QEC and cost stages.

* **Physical sweep**, N = 10, 100, 1000 cells: `scale.physical.<N>.*`.
* **Logical sweep**, L = 10, 100, 1000 logical qubits: `scale.logical.<L>.*`.
  The code distance is chosen self-consistently: the effective error at the
  processor size (crosstalk range, module links, multiplexed readout time)
  sets the distance, which sets the size. Policy `processor_budget` (default)
  keeps the processor's failure budget per round constant, i.e. the target
  per logical qubit is 10^-6 / L, so d grows ~ log L and the physical qubits
  ~ L log^2 L. Policy `per_qubit` keeps 10^-6 for every L.
* **Reference scale** = the largest L; aliased as `scale.ref.*` for
  objectives and constraints.
* **Scaling laws**: each quantity is evaluated on a dense log grid
  (10 ... 10^6 cells, 1 ... 10^4 logical qubits) and classified as O(1),
  O(log N), O(sqrt N), O(N), O(N log N), O(N log^2 N), O(N^1.5), O(N^2),
  O(1/sqrt N), O(1/N), exp(+N) or exp(-N), using the upper 40 % of the grid
  (the asymptotic regime). Integer staircases (tiles, modules) fall back on the
  tail exponent and are marked "stepwise". The tail exponent d ln q / d ln N is
  reported next to every label (`scaling.<sweep>.<q>.exponent`); cost and
  power are classified on their size-dependent part.
* `scale.max_resource_exponent`: the largest tail exponent of total resources
  (qubits, lines, calibration, power, area, cost, links, modules) versus L.
  1 is linear; it is an objective of the scalable target.

Tracked quantities (requirement list -> output):

| requirement | output(s) |
|---|---|
| physical qubit count | `physical_qubits`, `fabricated_cells` (with spares) |
| QEC overhead | `physical_qubits_per_logical`, `qec_overhead` (2d^2-1), `code_distance` |
| connectivity | `connectivity` (usable degree) |
| coupling selectivity | `spectral_crowding` (cells per spatial channel), `selectivity_margin` |
| crosstalk | `crosstalk_error` (per cell per round at size N) |
| correlated errors | `correlated_error_rate`, `correlated_cluster` (shared-line fan-out) |
| readout / control channels | `readout_channels`, `control_channels`, `external_io` |
| calibration complexity | `calibration_parameters`, `calibration_time` |
| power, area | `power`, `power_density`, `area` (+ per logical qubit) |
| fabrication / placement yield | `array_yield`, `placement_array_yield` |
| routing | `routing_overhead` (lattice surgery), `wiring_dilution` (escape) |
| interconnect overhead | `modules`, `interconnect_links` |
| total cost | `total_cost`, `cost_per_logical_qubit` |

## Structural relations (real) and toy rules

Real (counting or cited constructions, `alphaqchip.scaling.structure`):

* lines per tile of n cells: individual λn, crossbar 2λ⌈√n⌉ (rows +
  columns, coincidence addressing), frequency multiplexed λ⌈n/m⌉, global λ;
* spatial crowding ⌈(s/p)²⌉ cells per channel for resolution s and pitch p;
* perimeter escape: 4√n·p·layers/w tracks of pitch w leave a √n×√n tile
  (the I/O argument behind Rent's rule; Franke et al., Microprocess.
  Microsyst. 67, 1 (2019));
* power-law crosstalk lattice sums (dipolar: Σ'(x²+y²)^-3 = 4ζ(3)β(3),
  tested);
* rotated surface code 2d²−1 cells; Litinski's lattice-surgery blocks
  (compact 1.5L+3, intermediate 2L+4 patches; Quantum 3, 128 (2019));
* module grids: 2M−2√M shared edges of √n working cells.

Toy rules (replace before drawing conclusions):

| rule | replacement |
|---|---|
| crosstalk adds in quadrature over partners; gate-declared crosstalk is in the cell error at nearest-neighbour strength | measured crosstalk matrices; Hamiltonian simulation of the array |
| idle error grows linearly with round time (time-multiplexed readout) | compiled schedules per architecture |
| two-qubit errors across module boundaries: share = boundary links / couplings, error composed with `link_error` | link models (heralded entanglement + distillation) in Stim |
| a shared-line fault counts toward the logical error only if its fan-out reaches (d+1)/2 cells | correlated-noise circuits in Stim |
| spares: reconfigurable arrays fabricate N / yield cells; otherwise a module needs every cell | defect-tolerant code deformation, yield data |
| calibration: parameters per cell, coupling, significant crosstalk pair and spectral neighbour | calibration graphs and measured drift |
| per-channel, module and link costs and powers; power-density limit | sourced engineering data |

## Credible path

At the reference scale every check must hold (margins ≥ 1; constraint group
`scalability`, hard, log10 violations give the search a gradient):

| check | output | fails when |
|---|---|---|
| threshold | `threshold_margin` | p_eff at that size ≥ threshold |
| distance | `distance_reachable` | no d ≤ d_max meets the per-qubit target |
| addressing | `selectivity_margin` | more cells share a spatial channel than spectral slots exist |
| module_io | `io_margin` | one tile needs more external lines than a module offers |
| interconnect | `interconnect_ok` | more than one module but no module-to-module link |
| module_yield | `module_yield_margin` | non-reconfigurable module yield below `min_module_yield` |
| power_density | `power_density_margin` | on-chip dissipation per area above the limit |
| wiring | `wiring_margin` | wiring escape pushes near-field-coupled cells apart |
| correlated_errors | `correlated_margin` | shared-line faults exceed the per-qubit target |

`scale.credible_path` is the per-sample conjunction; reports name the failing
checks. Missing descriptors are flagged (e.g. no on-chip dissipation given:
the power-density check passes by default).

## Reading the reports

`alphaqchip evaluate ...` appends the scalability section: credible path and
pass rate per check, P(feasible) per target, the physical and logical sweeps
with the law (tail exponent) of each quantity. `alphaqchip demo` and
`alphaqchip search` add a table with, per architecture, its variant closest
to a credible path, and the designs per target.

What the toy seeds show (2026-10-04, TOY, not findings): every 300 K seed
fails at 1000 logical qubits. Molecular and defect arrays are packed far
below their addressing resolution (1.5-10 nm pitch against 20-300 nm
electrodes or optics), so thousands of cells would have to be separated
spectrally; global drives make one line fault a tile-wide correlated error;
I/O-limited small modules with lossy links raise the effective error at
scale. These are the levers the requirement-exploration variables (spectral
slots, tile size, on-chip demultiplexing) let the search quantify.
