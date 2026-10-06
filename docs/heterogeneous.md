# Heterogeneous architectures

> TOY / NOT EXPERIMENTAL DATA. The platform values come from the toy seeds;
> nothing below is a statement about real devices.

No single technology has to perform every function of a logical qubit.
AlphaQChip lets different physical platforms specialise in quantum memory,
processing, two-qubit coupling, initialisation, readout, interconnect and
error-correction ancillas. Heterogeneous designs are first-class candidates:
one builder produces both homogeneous and heterogeneous designs. The optimiser
searches role assignments and can find out whether a heterogeneous design
outperforms every homogeneous one, under each target separately. It never
names a single winner. Endohedral fullerenes are one platform among several.

Builder `heterogeneous_roles` (`src/alphaqchip/architectures/heterogeneous.py`),
library `configs/architecture/heterogeneous/role_library.yaml`, search
`configs/search/toy_heterogeneous.yaml`.

## Roles

| role | in the model | enters the evaluation as |
|---|---|---|
| memory | data component: `<platform>.nuclear` or `<platform>.electron` | data qubit of the cell (idle errors, single-qubit gates) |
| processor (QEC ancilla) | electron of one platform | ancilla component; its link entangles neighbouring cells |
| two-qubit coupler | the processor's `link` (v1) | inter-cell gate `cz_ee` (near-field) or `ent_ee` (optical) |
| readout | platform whose electron's native single-shot readout is used | interface swap to that electron, then its readout |
| initialisation | platform whose electron's native initialisation is used | its initialisation, then an interface swap to the processor |
| interconnect | platform whose module-to-module link is used | `scaling.module.interconnect` and `link_error` |
| electronics | `chip.io_demultiplexing` (on-chip semiconductor demultiplexing) | internal lines per external I/O line in the scaling layer |

Electrons of two different platforms that exchange states are joined by an
interface coupling (`params.interface`, per pair `params.interfaces["a+b"]`)
with one swap operation. TOY rule: a swap counts as one two-qubit operation
on that coupling. Its duration comes from the coupling strength (dipolar,
from the distance) and its error from the interface's control error.

## Platform library

The four entries of the library are the single-platform seed configs, pulled
in by Hydra instead of being copied:

```yaml
defaults:
  - /architecture/fullerene/full_15n_c60@params.platforms.fullerene
  - /architecture/molecular_spin/generic_s_half@params.platforms.molecule
  - /architecture/sic/sic_vsi@params.platforms.sic
  - /architecture/diamond/nv_like@params.platforms.diamond
  - _self_
```

Editing a seed therefore changes the library too. The library adds what the
seeds do not cover. All of these additions are TOY:
- a 15N ligand nuclear memory on the molecule;
- near-surface defect depths of 1 nm, which are a geometric descriptor only;
- the interface coupling: magnetic dipolar, 1 nm ± 0.2, control error 5e-3 ×/ 3.

The default role assignment is the example from the requirement:
- the molecule's 15N nuclear spin is the memory and its electron the processor;
- a near-surface V_Si in 4H-SiC handles optical readout and initialisation;
- the SiC entry provides the photonic module link.

```bash
alphaqchip evaluate architecture=heterogeneous/role_library
alphaqchip evaluate architecture=heterogeneous/role_library architecture.params.roles.readout=fullerene
alphaqchip search search=toy_heterogeneous
```

Candidate names summarise the roles. For example,
`proc molecule | mem molecule.n | read+init+link sic` means the molecule is
the processor, its nucleus the memory, and SiC handles readout, initialisation
and the module link. A homogeneous design is named like `sic only | mem sic.e`.

## Cell sequences

| memory | two-qubit gate | measurement | reset |
|---|---|---|---|
| processor electron | `cz` | `R` | `I` |
| processor's nucleus | `cnot_en, cz, cnot_en` | `cnot_en, R` | `I, cnot_en x3` |
| electron of platform M | `swap, cz, swap` | `swap, R` | `I, swap` |
| nucleus of platform M | `cnot_en(M), swap, cz, swap, cnot_en(M)` | `cnot_en(M), swap, R` | `I, swap, cnot_en(M) x3` |

`R` is `readout_e` of the processor, or `swap(read, proc), readout_e(read)`
when another platform reads out. `I` is `init_e` of the processor, or
`init_e(init), swap(init, proc)` when another platform initialises.

## Chip composition

A homogeneous assignment uses the platform's own blocks unchanged. It
therefore reproduces the single-platform seed exactly:
`tests/unit/test_heterogeneous.py` checks that every pipeline output is
identical under identical random draws. This holds for fullerene, SiC and
diamond, each with electron and with nuclear memory. Heterogeneous designs
follow these TOY rules:

| quantity | rule |
|---|---|
| magnetic field | one field per chip: `params.magnetic_field`, default the processor's design field |
| cell pitch | the processor's link distance (near-field) |
| optical access, microwave delivery, wiring | union over active platforms |
| manufacturing, cost | processor's blocks; every other active platform adds a `PartSpec` (one site per cell) |
| cell yield | product over all parts (each part's own yield model, Gaussian placement against the pitch) |
| cost, power, heat per cell; fixed cost and power | sum over parts (absent part inputs count as zero) |
| manufacturing complexity | largest base score, least mature deterministic placement, plus the existing per-material-kind penalty |
| control | one control scheme per tile (otherwise rejected); control lines per cell add |
| readout scheme and multiplexing | readout platform |
| addressing resolution / spectral slots | coarsest resolution / fewest slots of the active platforms |
| module (tiles, area, I/O, wiring) | processor's; interconnect kind and link error from the interconnect platform |
| calibration parameters per cell | sum; crosstalk range: processor's |
| `chip.cells_per_tile`, `chip.io_demultiplexing`, `chip.spectral_slots` | override the composed value |

The interconnect platform must be active in the cell. If it has no other
role, its electron sits in every cell, which is conservative because only
boundary cells need it, and it must provide a module link.

## Rejected combinations

Combinations that this model cannot build raise an error with the reason. An
NSGA-II search builds every proposal before evaluating it. It redraws
unbuildable proposals, up to `search.proposal_tries` times (default 20), so
evaluations are not wasted on them. The report counts the redrawn proposals
and the few that are still evaluated as invalid, grouped by reason.

1. **Two host crystals.** Defects in SiC and in diamond cannot meet within a
   near-field distance. Bonded heterostructures are not modelled in v1.
2. **Defect too deep.** A defect deeper below the surface than the interface
   distance cannot take part in the interface.
3. **No coupling selectivity.** A magnetic-dipolar interface must couple its
   own processor `interface_selectivity` (S, default 10) times more strongly
   than the nearest neighbouring processor. The best placement is directly
   above or below the own processor, so a neighbour at the pitch `a` sits at
   √(a² + r²). With couplings ∝ d⁻³ (angular factors ignored), the condition
   (√(a² + r²) / r)³ ≥ S becomes **r ≤ a / √(S^(2/3) − 1)**:

   | processor pitch | limit at S = 10 |
   |---|---|
   | 1.5 nm (fullerene) | 0.79 nm |
   | 2 nm (molecule) | 1.05 nm |
   | 10 nm (SiC, diamond) | 5.24 nm |

   Exchange interfaces decay exponentially and are not checked this way.
4. **Interconnect-only platform without a module link.**

## Homogeneous vs heterogeneous in the search report

A design is heterogeneous when two or more platforms share its cell functions:
memory, processor, readout, initialisation and coupler. The module interconnect
is not counted, so SiC with photonic module links is still homogeneous. The
existing `hybrid/fullerene_sic` and `hybrid/spin_photonic_sic` seeds are
heterogeneous. `CandidateEvaluation.platforms` records the platform for each
role, and the outputs `architecture.platform_count` and
`architecture.fabricated_parts` are available as objectives or constraints.

For every target, the section "Homogeneous vs heterogeneous designs" of the
search report lists:
- the feasible designs per class;
- which classes the non-dominated set of all feasible designs contains;
- the best design of each class for every primary objective.

If neither class has a feasible design, it lists the design of each class
closest to the QEC threshold.

The first generation of `toy_heterogeneous` contains all eight homogeneous
assignments (four platforms, each with electron or nuclear memory) and two
heterogeneous examples. This matters because homogeneous assignments make up
under 1 % of the role space and would otherwise be rarely sampled. The
comparison search has no requirement-exploration variable that only one class
has. An interface-error target, for example, would give heterogeneous designs
a free knob: an earlier run put it at its 1e-5 bound. Shared knobs (link
distances, tile size, on-chip electronics) act on both classes.

### Example run (TOY, 2026-10-05, seed 20261003, 64 × 40 NSGA-II)

This run includes the electron-flip dephasing of nuclear spins and redraws
unbuildable proposals.

- **Designs:** 2,344 distinct designs evaluated (149 homogeneous, 2,195
  heterogeneous). 4,587 proposals were redrawn before evaluation, 3,014 of
  them for combining SiC and diamond; only 9 genomes were evaluated as invalid.
  The previous run evaluated 974 designs and wasted 62 % of its genomes.
- **Isolated qubit:** both classes are on the non-dominated set (12
  homogeneous, 14 heterogeneous).
- **Logical qubit and scalable architecture:** no design of either class is
  feasible. Nearest to threshold: heterogeneous p_eff / threshold = 3.5
  (`proc diamond | mem diamond.e | read fullerene`); homogeneous 10.2
  (`diamond only | mem diamond.n`).
- **Where the gap comes from:** the QEC round time. The toy NV readout is
  repetitive, so a round takes 10.1 ms; borrowing the fullerene's electrical
  readout, which is *hypothetical* in the seed, shortens it to 36 µs. The idle
  error falls from 0.072 to 0.006.
- **Memory choice:** before the electron-flip dephasing was included, the best
  heterogeneous design kept its data in the ¹⁵N nucleus. Now it uses the
  electron. With electron T1 between 0.1 and 5 ms at 300 K, a strongly coupled
  nuclear memory is limited to 2 T1,e and no longer pays for its transfer gates.
- **How to read it:** this is a requirement, not a finding. A heterogeneous
  design gains here only if a fast single-shot readout can be attached about
  1 nm from the processor.

### At circuit level (TOY inputs, 2026-10-06, `physics=circuit`, 64 × 40 NSGA-II)

The same search with the surface-code law calibrated per design by Stim +
PyMatching (`docs/qec.md`) ran in about 20 minutes on 8 workers.

- **Designs:** 2,490 distinct designs (145 homogeneous, 2,345 heterogeneous).
- **Isolated qubit:** both classes are on the non-dominated set (33 / 44).
- **Logical qubit and scalable architecture:** nothing feasible in either
  class. Nearest to threshold: heterogeneous 1.5×
  (`proc diamond | mem diamond.n | read molecule`), homogeneous 5.8×
  (`sic only | mem sic.n`). The toy law gave 3.5× and 10.2×.
- **Why the gap to threshold shrinks:** the leading designs' noise is
  dominated by measurement and reset errors (about 0.12 and 0.11). The
  surface code tolerates those much better than gate errors, so their
  calibrated thresholds are 1.6-2.3 % in p_eff units instead of the toy 1 %.
- **What does not change:** the heterogeneous designs gain by borrowing a
  fast readout that is *hypothetical* in the toy seeds (molecular or
  fullerene electrical readout). The SiC design's readout is saturated
  (error 0.5), so it needs more than its 5.8× shows.

The verdict is the same in both laws: the heterogeneous class is about 3-4×
closer to threshold, conditional on a fast near-field readout partner.

What it would take, simulated rather than inferred: halving the borrowed
readout error and the reset error to 0.05 moves the leading design only from
1.5× to 1.3× above threshold. Its cell-level measurement error stays around
0.1 because the measurement path includes the interface swap, so the
interface gate is the next bottleneck.

### Robustness of the verdict (TOY, 2026-10-05, 64 × 20 per scenario)

`scripts/heterogeneous_sensitivity.py` reruns the search with one assumption
changed for every design (`FamilySpace.fixed`). It varies the interface
selectivity margin S and the depth of the near-surface SiC and diamond
defects. The numbers are p_eff / threshold of the design nearest to threshold;
no design is feasible in any scenario.

| scenario | homogeneous | heterogeneous | ratio | isolated-qubit front (hom / het) |
|---|---|---|---|---|
| baseline: S = 10, depth 1 nm | 10.2 | 3.5 | 2.9 | 12 / 12 |
| S = 3 | 10.6 | 3.4 | 3.1 | 10 / 22 |
| S = 30 | 9.9 | 3.2 | 3.1 | 11 / 15 |
| depth 0.5 nm | 10.0 | 3.4 | 2.9 | 9 / 23 |
| depth 2 nm | 10.3 | 4.3 | 2.4 | 17 / 21 |

- **Search noise:** homogeneous designs do not depend on either assumption,
  so their 9.9-10.6 spread is the run-to-run noise of the search (about
  ±4 %).
- **Depth:** the only effect clearly above that noise. At 2 nm, interfaces
  need r ≥ 2 nm, so the dipolar swaps are weaker and slower.
- **Verdict:** stable in every scenario. The nearest heterogeneous design is
  2.4-3.1× closer to threshold, both classes appear on the isolated-qubit
  front, and the leading design is always a diamond processor with the
  fullerene's hypothetical fast readout.

## Known limitations (v1)

- Interface physics is a generic swap on a point-dipole coupling. Spectral
  selectivity between dissimilar spins, and the interface's always-on coupling
  to neighbouring cells, are not in the error model; selectivity is only a
  build-time rule.
- Near-surface defects keep their bulk coherence: surface noise is not modelled,
  which is optimistic.
- Nuclear T2 includes random electron flips at the electron's T1 (exact
  telegraph model, `docs/physics_contracts.md`). Electron jumps caused by
  ancilla resets and readouts during a round are not included yet, which is
  optimistic for nuclear memories that share a site with their ancilla.
- There is one control scheme per tile and one magnetic field per chip. The
  coupler is always the processor platform.
- The role library holds spin-site platforms only. Photonic, superconducting and
  semiconductor cells stay separate families, and `hybrid/spin_photonic_sic`
  covers an optical coupler.
- Redrawing builds each proposal (about 20 ms) and steers the search away from
  combinations that are rarely valid. The redraws are reported. When
  `proposal_tries` is exhausted, an invalid genome is still evaluated (and
  recorded), so no region is excluded silently.

To add a platform, write a `Platform` class (a site block plus `ChipBlocks`,
`site_materials`, `host_crystal`, `depth`), map its seed builder in
`SEED_BUILDERS`, and add the seed to the library defaults and to the role
choices of the search.
