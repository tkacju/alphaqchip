# ¹⁵N@C₆₀ material combinations from real data only

```bash
python scripts/nc60_host_screen.py --cce 30            # database screen: C60 host crystals (COD, MP)
python scripts/nc60_combination_search.py              # NSGA-II, strict evaluation, verification
python scripts/nc60_host_sweep.py                      # leading designs in every screened host
python scripts/nc60_references.py                      # each partner alone, for comparison
python scripts/nc60_what_if.py                         # one improvement at a time
python scripts/nc60_class_grid.py --partners c_hbn c_hbn_13c --out results/nc60_frontier_grid
python scripts/nc60_partner_targets.py                 # what a partner material must reach
```

**Question** (2026-10-09): which combination of materials around ¹⁵N@C₆₀ comes closest to the
error-correction threshold at ≥ 250 K? Use the databases and as many iterations as needed, and
no placeholder values.

## Method

**Evaluation.** Every combination is built from the real-data library
(`configs/strict/nc60_library.yaml`, sources in `docs/data_sources.md`). It is evaluated by the
strict evaluation (`docs/strict_mode.md`): circuit-level surface code (Stim + PyMatching),
every unknown replaced by an explicit bound or requirement. No TOY or heuristic value
enters any number reported here; `tests/unit/test_strict.py` enforces this.

**Search space** (`alphaqchip.strict.nc60`, `alphaqchip.strict.search`):

- **Cell design.**
  - *molecule*: N@C₆₀ only, thermal reset.
  - *mol_proc*: the N@C₆₀ electron is the processor; a partner initialises and/or reads it
    through a swap.
  - *partner_proc*: the partner is the processor; N@C₆₀ is its memory.
  - The partner alone is evaluated apart, as a reference.
- **Data carrier**: the ¹⁵N nucleus or the N@C₆₀ electron.
- **Partner**: NV⁻ (diamond), V_Si⁻ (4H-SiC), V_B⁻ (hBN); since the second round also the
  carbon-related hBN defects `c_hbn` (S = 1, axis in the layer plane; Stern et al. 2024) and
  `c_hbn_13c` (S = 1/2 with a strongly coupled ¹³C; Gao et al. 2025). The pentacene triplet is a
  data gap: its g factor is not in the cited sources.
- **Routes**: the partner's measured initialisation and readout (NV: steady-state or real-time
  charge initialisation; spin-to-charge or ¹³C-repetitive readout), its unmeasured `native`
  routes, thermal reset, or direct readout of the molecule.
- **Geometry**:
  - cell pitch 1–40 nm;
  - partner depth 3–25 nm (defects), hBN layer 0–3, or co-crystal distance;
  - molecules sit on the substrate at their van der Waals standoff (cage spacing − cage
    radius, from the database structure).
- **Operating point**: field 0.05–1 T, temperature 250–300 K.
- **Detuning of identical neighbours** (see "Physics rules"):
  - `hyperfine`: measured;
  - `gradient`: a field gradient, not in the data; counted as an unknown and reported with
    the size it needs.

**Physics rules** (exact relations and design rules, no fitted values):

1. **Swap.** Three CNOTs, i.e. three CZs at 1/(2J) of the secular dipolar coupling plus three π
   pulses on each spin. Both spins decohere over the whole swap; the measured pulse errors
   compose into it.
2. **Electron-nuclear gates.** The selective microwave π pulse (80 ns) and the microwave + rf
   transfer (10.08 µs, 3 % error measured at 10 K) of Brown et al. (2011).
3. **Selectivity (design rule, factor 10).** A partner couples to every other molecule at most
   1/10 as strongly as to its own (secular dipolar couplings to three neighbour shells).
4. **Secular CZ (design rule, factor 10).**
   - *Unlike spins.* A partner and its molecule must be detuned by ≥ 10 J. Their qubit
     frequencies come from the measured g and zero-field splittings at the chosen field.
   - *Identical spins in neighbouring cells* need the same. The only measured detuning is the
     hyperfine:
     - ¹⁵N@C₆₀ with neighbours held in opposite nuclear states: 22 MHz;
     - NV with ¹⁴N in mI = ±1: 4.28 MHz.
   - With data in the ¹⁵N nucleus the nuclear states hold the data, so no fixed detuning
     exists.
5. **Partner qubit** (exact). An S = 1 partner's qubit is its two lowest levels, from the
   spin Hamiltonian D (S_z² − 2/3) + E (S_x² − S_y²) + g μ_B B·S in the field along the normal.
   Its couplings scale with the change of its ⟨S⟩ between those levels (1 for an axis along
   the field; 0.995 for the in-plane `c_hbn` axis at 0.35 T), and the selectivity rule takes
   the worst in-plane orientation. Which of an in-plane defect's x and y axes lies along the
   normal is not in the data: the one with the smaller partner–molecule detuning is used. A
   strongly coupled nucleus shifts the partner line by |A|/2 (`c_hbn_13c`: 145 MHz).

**Objectives** (NSGA-II, population 48, 40 generations):
- the bound;
- the requirement;
- data coverage (dossier);
- the number of unknowns.

The Pareto set is verified with 1000 logical errors per fit point and three Stim seeds.

## Result

**Scope (2026-10-09).**
- NSGA-II: 1,908 combinations, 903 evaluable.
- Systematic grid over 84 design classes: 5,200 points, 1,780 evaluable.
- Partner-alone references: 168 grid points.
- The leading designs re-evaluated in 24 database hosts with a computed nuclear bath.
- Pareto set verified with three Stim seeds at 1000 logical errors per point.

**Answer.** On measured data, no combination of ¹⁵N@C₆₀ with these materials reaches the
surface-code threshold at 250–300 K. The test is the optimistic bound: every never-measured
operation is set to perfect.

| best of each kind (verified or grid at 500 errors) | bound | what limits it |
|---|---|---|
| N@C₆₀ processor (data in its electron), hBN V_B⁻ initialiser one layer below, direct molecule readout, 3 nm pitch, measured (¹⁵N) detuning | 0.63–0.66 | V_B⁻'s 18 µs T₁ dephases the molecule through their 106 MHz coupling; swap decoherence (V_B⁻ T₂ 2 µs); flips of neighbouring molecules |
| same with a V_Si⁻ partner 3 nm deep, 4 nm pitch | 0.61–0.63 | geometry: a ≥ 3 nm deep partner forces ≥ 4 nm pitch, slow molecule-molecule CZ (J ≈ 0.8 MHz); neighbour flips |
| N@C₆₀ alone, thermal reset | ≤ 0.34 | thermal polarisation at 9.8 GHz and 300 K is 0.16 %: reset is a coin flip |
| any NV design (all measured routes) | ≤ 0.28 | room-temperature readout (32 % in 0.5 ms, or 4 % in 120 ms) and initialisation (19 % in 2 µs, or 6 % in 7 ms) |
| data in the ¹⁵N nucleus (any partner) | ≤ 0.57 | e→n transfer (3 % at 10 K, plus 10 µs of room-temperature decoherence); no fixed detuning between neighbours |

**The only region above threshold** needs a field gradient, which is not in the data:
- the design: N@C₆₀ processor with data in its electron, V_B⁻ two layers below (1.33 nm),
  direct readout, 1.34–1.5 nm pitch, 250 K;
- the gradient detunes neighbouring molecules by 10 J and must be ~6 mT/nm. Micromagnets in
  silicon spin-qubit devices give ~0.18 mT/nm (Co, inferred from qubit frequencies); > 1 mT/nm
  is reported for Fe (field-mapped). Neither value is in the library.
- **Bound 1.27** (1.18–1.36 over three Stim seeds; 1.18 at 500 errors in the grid). Every
  unknown error together must be ≤ 0.13–0.20 %.
- Each unknown alone, everything else perfect:

| unknown | requirement |
|---|---|
| N@C₆₀ single-molecule readout | ≤ 10 % error, ≤ 0.1 µs |
| V_B⁻ initialisation (one defect) | ≤ 2 % error, ≤ 0.14 µs |
| V_B⁻ π pulse | ≤ 1.4 % error, ≤ 25 ns |
| molecule-molecule CZ control | ≤ 0.21 % |
| crosstalk per round | ≤ 2.2 % |
| swap control | ≤ 4.4 % |

**What one improvement does** (best measured-detuning design, values labelled as requirements;
`scripts/nc60_what_if.py`):

| change | hBN V_B⁻ design (0.63) | V_Si⁻ design (0.63) |
|---|---|---|
| N@C₆₀ microwave drive 2× / 4× faster | 0.72 / 0.71 | 0.66 / 0.66 |
| partner T₁ and T₂ 3× longer | **1.06** (unknowns ≤ 0.05 %) | 0.63 |
| partner T₁ and T₂ 10× longer | **1.33** (unknowns ≤ 0.16 %) | 0.65 |
| N@C₆₀ T₂ 2× longer | 0.70 | 0.78 |

**References: each partner alone** (`scripts/nc60_references.py`):
- NV⁻: 0.11, limited by its measured readout and initialisation.
- V_B⁻: 0.19, limited by its 18 µs T₁.
- V_Si⁻: **11.2**, with a gradient and its own unmeasured single-spin initialisation and
  readout.

At room temperature N@C₆₀ is the weak link in every role. Its electron T₁ (~120–170 µs, Orbach)
sets the floor.

**Hosts** (`scripts/nc60_host_sweep.py`, 24 database hosts):
- The leading designs score the same, within Stim noise, in every host without protons near
  the cage: C₆₀ polymorphs, C₆₀ with O, S, Cl, Br or N co-formers. Their CCE bath limits are
  0.5–2.0 ms, against a T₁-limited ~100 µs.
- Protonated co-crystals are 5–8× worse: bath T₂ 4–19 µs, and their larger cage spacing breaks
  the geometry.
- CCE convergence: 25 vs 30 Å bath radius changes T₂ by < 1 %.

## What would change the verdict

1. **A partner spin with a long T₁ that sits ~1 nm from the molecule and can be optically
   polarised and read.**
   - V_B⁻ needs ≥ 3× its room-temperature coherence; its T₁ is phonon-limited.
   - A photoexcited triplet that decays to a spinless singlet after use avoids partner-flip
     dephasing altogether. Pentacene is not evaluable yet: its g factor is missing from the
     cited sources.
2. **Single-molecule N@C₆₀ readout** in ≲ 0.1–1 µs. Never demonstrated at any temperature.
3. **A detuning scheme for identical neighbouring molecules** beyond the 22 MHz hyperfine:
   gradients of several mT/nm, or alternating species.
4. **The N@C₆₀ electron T₁ in solid hosts at 250–300 K** (the Orbach floor). One ESR
   measurement replaces the transferred CS₂ values.

## Second round: frontier partner materials (2026-10-09)

**Question.** Do partner materials reported in 2022–2026 change the verdict?

**New partners** (single spins, room temperature; `docs/data_sources.md`):
- `c_hbn`: carbon-related S = 1 defect in hBN (Stern et al. 2024). D/h = 1.97 GHz, axis in the
  layer plane; T₁ = 35–200 µs; Hahn T₂ = 228 ns; initialisation 30–100 µs.
- `c_hbn_13c`: carbon-related S = 1/2 defect with a ¹³C (Gao et al. 2025). T₁ = 144 µs; Hahn
  T₂ = 148 ns; initialisation pulse 10 µs; 145 MHz line shift.

**Answer: no.** Every class with these partners is ruled out
(`scripts/nc60_class_grid.py --partners c_hbn c_hbn_13c`). Bound in the two leading cell
designs (`scripts/nc60_partner_targets.py`):

| partner | measured detuning, 3 nm pitch | gradient, 1.5 nm pitch |
|---|---|---|
| V_B⁻, T₂ = 2 µs (library) | 0.66 | 1.40 |
| V_B⁻, T₂ = 62 ns (Haykal 2022, measured) | 0.31 | 0.37 |
| `c_hbn` as measured | 0.09 | 0.10 |
| `c_hbn`, initialisation 0.1 µs (target) | 0.44 (Hahn T₂ only: 0.29) | 0.45 (0.34) |
| `c_hbn_13c` as measured / initialisation 0.1 µs (target) | 0.10 / 0.31 (2 nm away) | not buildable |

**Partner target map** (V_B⁻'s spin Hamiltonian and geometry with target T₁, Hahn T₂ and
initialisation time). Threshold needs all of:
- T₁ ≥ 50–100 µs;
- T₂ ≥ 2–5 µs (≥ 1–2 µs with a gradient);
- initialisation ≲ 0.1–0.2 µs. With 1 µs the best point is 0.67; with 10 µs, ≤ 0.22.

**Caveats.**
- The swap's average infidelity is charged to the reset as a flip probability. For a fresh
  partner, most dephasing does not flip the reset outcome, so the T₂ requirement is likely
  over-stated. To be modelled next.
- DD coherence enters only for sequences that fit in a gate (≤ ~16 pulses).

## Third round: a partner database and screen (2026-10-09)

```bash
python scripts/nc60_partner_targets.py --distance       # how far the partner may sit
python scripts/partner_screen.py                       # 20 room-temperature spins vs the spec
python scripts/nc60_partner_targets.py --conditional    # leading candidates near the molecule
python scripts/nc60_partner_targets.py --near-surface   # the near-surface SiC divacancy
```

**Spec.** From the target map and the distance sweep:
- C1 T₁ ≥ 50 µs (18 µs with a gradient);
- C2 Hahn T₂ ≥ 2 µs (1 µs);
- C3 initialisation ≤ 2 % in ≤ 0.2 µs;
- C4 within 2.7 nm of the molecule with coherence intact (a strong partner stays above
  threshold up to 2.7 nm, not beyond 3.4 nm);
- C5 detuning ≥ 10 J.

**Screen** (`alphaqchip.strict.partner_screen`; unknowns never count as passes).

| rank | candidate | passes | blocks |
|---|---|---|---|
| 1–2 | V_Si⁻ and divacancy PL6 in 4H-SiC (bulk) | C1, C2, C5 | C4 (measured only deep); C3 unknown |
| 3 | NV⁻ | C1, C2, C5 | C3 (19 % in 2 µs); C4 |
| 7 | near-surface PL6 (alkene-terminated SiC, Li et al. 2025) | C1 (85 µs), C5 | C4 ×0.74 (1 nm passivation); C2 unknown (T₂* = 1 µs only); C3 unknown |
| – | molecular radicals | C4 | C5 (g ≈ 2 like N@C₆₀), plus T₂ or T₁ |
| – | photoexcited triplets | C2, C4 (C1 does not apply) | C3 (pentacene 24 %) |

**Strict bounds.**
- *Conditional* (bulk values assumed near the surface, initialisation not measured):
  - divacancy at 1–1.5 nm depth: 1.29–1.30 (2.26 with a gradient);
  - V_Si⁻ at 2 nm: 1.20;
  - with 1 µs of initialisation: ≤ 0.59.
- *Near-surface PL6, as measured:* 0.31.
  - with the deep echo T₂ (23 µs): 0.48;
  - with a 0.3 nm passivation layer: 0.45;
  - both: 0.92.
- *Pentacene* (permanent-partner model): 0.25–0.32.

**Host nuclear baths** (`alphaqchip.spin.bath_scaling`, Kanai et al. 2022): diamond 0.99 ms,
4H-SiC 1.14 ms, ZnO 1.7 ms, C₆₀ 2.1 ms. The nuclear bath does not limit these hosts at room
temperature. hBN is outside the law's dilute range.

## Verification and corrections (2026-10-10)

The five best results of the third round were verified step by step
(`scripts/verify_best_results.py`; report `outputs/2026-10-10_verification-best-results.md`
in the project folder).
- **Arithmetic: correct.** An independent re-implementation agrees with every pipeline value to
  ≤ 1×10⁻¹³, and an independent Stim build reproduces the crossings.
- **Model: three errors, all optimistic, now fixed:**
  - the secular rule checked only the partner's qubit line, so V_Si⁻'s resonant
    +1/2 ↔ −1/2 line went unnoticed;
  - flips of neighbouring cells' partners were missing;
  - idle noise was depolarising and simulated in a Z-basis memory only.

| design | before | after |
|---|---|---|
| first-round best, V_B⁻ layer 1, measured detuning | 0.66 | 0.17 |
| first-round gradient design, V_B⁻ | 1.27–1.40 | 0.43 |
| V_Si⁻ designs (first round 0.61–0.63, third round 1.20–1.28) | – | invalid |
| near-surface PL6, as measured | 0.31 | 0.25 |
| near-surface PL6, echo T₂ 23 µs + 0.3 nm (what-ifs) | 0.92 | 0.57 |
| divacancy at 1 nm (what-if), measured detuning | 1.30 | 0.86 |
| divacancy at 1 nm (what-if), gradient | 2.21 | 1.43 (unknowns ≤ 0.24 %) |

The grids, target maps and distance sweeps above were computed before the fixes. Their values
are optimistic, by factors of 1.5–4 for V_B⁻ partners.

## Deep simulation of R4 (2026-10-11)

The one result left above threshold, R4 (the divacancy at 1 nm with a gradient, bound 1.43), was
simulated below the two-level abstraction. Code: `alphaqchip.spin.device_sim`,
`scripts/deep_simulation_r4.py`, `scripts/deep_simulation_qec.py`. Report:
`outputs/2026-10-11_deep-simulation-R4.md` in the project folder.

**Device physics.** Exact multi-level dynamics: S = 3/2 molecule, S = 1 partner, every
always-on coupling, the global drive.
- The N@C₆₀ lines are degenerate. A qubit pulse leaks (X/2 19 %, X 55 %) unless a static
  splitting D′ exists. Measured static values are ≤ ~15 MHz.
- The always-on couplings spread every line by 7.0 MHz (standard deviation), up to 24 MHz. The
  library's 6.25 MHz pulses then fail: X/2 2.6 %, X 34 %.
- With the neighbours included, X/2 meets the budget only for D′ ≈ 65–75 MHz and X only for
  ≈ 0.7–0.8 GHz.
- An unknown ¹⁵N state costs 46–67 %.
- A linear gradient leaves equal-frequency pairs (1–11 rad per round). Removing them needs
  9.4 mT/nm and 0.89 T across a d = 25 patch.
- The model's swap fails (57 %). A selective conditional pulse resets in 1×10⁻³ alone, but
  18 % in the array.

**Spin statistics.** The S = 3/2 relaxation is fitted to the measured T₂/T₁ ratios (Morton
2006). Per round:
- leakage 0.23–0.51 %;
- neighbour-flip dephasing 0.046–0.060 (the model has 0.0165);
- idle error 0.058–0.072 (0.027).

**Logical qubit.**
- The bound arithmetic holds at large distance: the crossing settles at about 1.5.
- Correlated flips, sampled exactly, lower Λ from about 1.5 to 1.26 (CSS).
- XZZX cuts cells about 5× under independent noise. With S = 3/2 statistics and correlations
  together, it reaches only Λ ≈ 1.02–1.19, i.e. 36,000 to 3.9 million cells for 10⁻⁶ per
  round. CSS is at threshold.

R4 is no longer reported as a threshold candidate. The multiplicity and crowding problems apply
to every design here that gates through the N@C₆₀ electron.

## Limits of this study

- **The cell designs are fixed** (four), as are the abstraction "one qubit per cell" and the
  design rules (selectivity and secular factor 10).
- **The design-rule factor moves the gap, not the verdict.** For the best measured-detuning
  designs, re-optimised over pitch and partner distance:

  | factor | hBN V_B⁻ design | V_Si⁻ design |
  |---|---|---|
  | 5 | 0.95 | 0.88 |
  | 10 | 0.57–0.66 | 0.61 |
  | 20 | 0.32 | 0.38 |

  A smaller factor tolerates larger residual couplings. The bound counts those as zero.
- **Neighbour flips are counted as independent errors, with spin-1/2 statistics.** Both are
  optimistic. The deep simulation of R4 quantifies them (section above).
- **Crosstalk of always-on couplings** is an unknown slot in the strict evaluation. The deep
  simulation shows it is not small at 2 nm pitch (section above).
- **Transferred values carry the largest uncertainty.** They are listed per result: N@C₆₀ T₂
  from CS₂; V_B⁻ and pentacene coherence from ensembles; NV values from bulk; the 10 K transfer
  error.
- **Photostability of N@C₆₀** under the partners' lasers is not modelled (Morton 2007 saw
  signal loss in toluene under light).
