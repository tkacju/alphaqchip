# Full-physics replacements for the simplified calculations (2026-10-18)

Branch `real-physics`, stacked on `experimental-gate0` (PR #17). Nothing is merged.

**Why.** Vineet's review of the candidate pipeline: "you still use toy calculations". This
document answers which calculations were simplified. It replaces the ones that decide the
current candidates and reports what changed.

**What "real" means here:**
- first-principles electronic structure (DFT), or exact spin dynamics with measured parameters;
- checked against published measurements.

These are still numerical predictions. No laboratory has measured anything for this project,
and no outside reviewer has checked these calculations.

**Tags:** [M] measured (published), [N] numerical (this work), [A] assumption.

## Summary

| result in the 13 Oct document | was | now | changes the verdict? |
|---|---|---|---|
| island swap error (H3) | 1.2e-3, assumed: (t_swap / 2) / T2, perfect pulses | **0.41 per swap** for the specified 14N swap (exact integration). 2.1e-3 only for a 15N-labelled molecule with circular rf and 3x bath tracking | **yes**: the island as specified fails at the swap; a redesign needs three new unmeasured elements |
| island Lambda (d 5->7) | 1.3-1.7 | below 1 (14N as specified); 1.10 / 1.22 / 1.52 for the 15N variants | yes (see above) |
| Brown 2011 "1.6-3 % floor" and its mechanism split | exp(-2 t_rf / T2e) decomposition | the floor is confirmed (2.5-3.1 % per transfer for one molecule with Brown's 10 us rf pulses); the split is not determined by the data; crosstalk to the other 15N line is the largest modelled term | the floor no; the split yes (withdrawn) |
| NV-13C 300 K no-go | 0 of 257 point-dipole orbits beyond 0.7 nm, by an interaction bound "for any local control" | 0 of 2,129 ab initio orbits at <= 3 T once the rf power is limited to 20 kHz; the bound alone does not exclude 26 near orbits | the verdict no; its basis and wording yes |
| E1 register couplings | point dipole | DFT: A_zz +1.5 to +2 %, A_perp +5 to +6 % | no (predicted ratio moves by ~10 %, far inside the frozen threshold) |
| stages 1-5 threshold scales | toy composition rules | not recomputed: superseded on 11 Oct by the exact multi-level simulation (stage 6) | no |

## 1. The audit: which numbers were simplified

| result | model behind it | simplification |
|---|---|---|
| stages 1-5: threshold scales (0.044-0.08, 13.9x, 0.17, R4 1.43) | circuit-level Stim on noise mixes composed by `toy.cell_noise` (`docs/physics_contracts.md`) | sequential error composition, coherence-limited gate errors, two-level spins |
| NV-13C 300 K no-go | majorization bound + measured T1 | 13C couplings from the point-dipole formula, Fermi contact neglected, every site closer than 0.7 nm excluded |
| E1 predictions | exact level-resolved readout channel | point-dipole tensor of the E1 register |
| island swap (H3) | `arch.highfid.swap_budget`: (t_swap / 2) / T2 | no spin dynamics; pulses perfect and perfectly selective; quasi-static noise ignored |
| Brown 2011 decomposition (Gate 0) | exp(-2 t_rf / T2e) and the BB1 gain | electron T2 as the only coherence mechanism |
| island Lambda | Stim with Pauli rates | the swap input above |

## 2. The island's swap, simulated pulse by pulse

**Model** (`alphaqchip.realphys.island_swap`, `scripts/real_island_swap.py`):
- **Molecule:** one N@C60-C9H8O molecule, field along its axis (the island's oriented film), 0.15 T.
- **Hamiltonian:**
  - S = 3/2 with D = 17.17 MHz and E = 0.39 MHz [M, this derivative];
  - 14N with A = 15.86 MHz [M]; or 15N with A = -22.25 MHz, by the moment ratio, for a
    15N-labelled derivative that has not been made.
- **Noise:** the island's own numbers (H1), quasi-static electron noise of 12.6 kHz rms and
  T2 = 2.09 ms [A].
- **Swap:** the island's own: an rf pi on the nitrogen in m_S = +1/2, then a Gaussian 0.9 us
  microwave pi.
- **Integration:**
  - **The design point:** the rf pulse is integrated exactly, with no rotating-wave
    approximation, in 2 ps steps.
  - **Scans:** a rotating-wave model with second-order Bloch-Siegert shifts, calibrated to the
    light-shifted resonance.
  - **Agreement:** the two agree, with pulse-only error 0.315 against 0.317 at the design point,
    and transition probabilities within 0.007.

**Results** (error per one-way swap [N]; the island assumed 1.2e-3 and needs <= ~4e-3 for
Lambda > 1.3; `figures/fig3_island_swap.png`):

| molecule, rf | rf field | pulses only | + T2 | + the island's quasi-static noise |
|---|---|---|---|---|
| 14N (the derivative that exists), linear | 6 mT (design) | 0.32 | 0.32 | 0.32 (exact integration: 0.41) |
| 14N, linear | 0.5 mT (28 us pulse) | 0.051 | 0.057 | 0.48 |
| 15N-labelled, linear | 6 mT | 1.8e-3 | 2.4e-3 | 1.4e-2 |
| 15N-labelled, circular | 6 mT | 1.1e-4 | 7.6e-4 | 1.24e-2 |
| 15N-labelled, circular | 10 mT | 3.0e-4 | 7.3e-4 | 5.9e-3 |
| 15N-labelled, circular, 3x slow-bath tracking (H7) | 6 mT | | | 2.1e-3 |
| 15N-labelled, circular, noise fully refocused | 6 mT | | | 7.6e-4 |

An error of 0.5 means the stored phase is completely lost.

**Why the specified swap fails:**
1. **14N has spin 1.** Its 0 <-> +1 and -1 <-> 0 transitions in one electron manifold are split
   only by second-order hyperfine terms (29 kHz at 0.15 T), while 6 mT gives a 214 kHz nuclear
   Rabi frequency. The pulse rotates the whole spin 1. It leaves 37 % of the population outside
   the qubit levels.
2. **Linear rf also drives the other electron manifold.** The m_S = -1/2 nuclear lines sit only
   2 gamma_n B0 away (1.1 MHz for 14N, 1.3 MHz for 15N). A circularly polarised field removes
   this.
3. **A plain swap does not refocus quasi-static noise.** The qubit sits in an electron or
   electron-nuclear coherence for the whole rf pulse. The island's own 12.6 kHz rms electron
   noise then costs ~1 % per swap at 6 mT. A round trip accumulates the phase coherently.

**14N variants that do not work either:**
- **Slower, selective pulses** fix point 1, but point 3 dephases them.
- **A pulse calibrated as a spin-1 rotation (pi/2)** does not invert on retrieval (round-trip
  error 0.09-0.6).
- **A 14N-specific optimal-control pulse** is untested.

## 3. The island's error suppression at the simulated swap

Gate 0 requirement-scan sampler, unchanged (Phase IV complete flag-reset channel, Protocol A,
design b, repair every 2 rounds, T2n 0.1 s, 40k / 24k shots) [N]
(`figures/fig6_island_lambda.png`):

| swap | swap error | Lambda 5->7 | eps_L(7) / matched one-nitrogen memory |
|---|---|---|---|
| 14N as specified | 0.41 | < 1 (off scale) | - |
| 15N, circular 6 mT, island noise | 1.24e-2 | 1.10 [1.06, 1.14] | 6.5 |
| 15N, circular 10 mT, island noise | 5.9e-3 | 1.22 [1.16, 1.29] | 2.9 |
| 15N, circular 6 mT, 3x slow-bath tracking | 2.1e-3 | 1.52 [1.41, 1.64] | 1.35 |

**Reading:**
- **The island as specified fails at its swap.**
- **A redesigned swap restores Lambda ~ 1.5 inside the model.** It needs three new unmeasured
  elements:
  - a 15N-labelled molecule;
  - circularly polarised rf at the molecule;
  - slow-bath tracking.
- **No point beats the matched one-nitrogen memory at d = 7.**

## 4. Brown et al. 2011, simulated pulse by pulse

**Model** (`alphaqchip.realphys.transfer`, `scripts/real_swap_dynamics.py`):
- **System:** 8 levels (S = 3/2, I = 1/2, |a| = 22 MHz, 0.35 T), in the doubly rotating frame.
  Exact second-order hyperfine energies are included.
- **The two lines:** both are present, so microwave pulses also excite the other 15N line
  22 MHz away.
- **Decoherence (Lindblad):**
  - electron T2;
  - nuclear T2 (135 ms [M]);
  - loss of the outer S = 3/2 coherences (none survives 70 us [M]).
- **Ensemble:** Gauss-Hermite averages over the ESR linewidth (< 0.6 MHz [M]), the NMR linewidth,
  and the microwave and rf field spreads.
- **Sequence:** the paper's transfer sequence (Fig. 1d).
- **Normalisation:** the paper's, against the Hahn echo with tau = 140 us.

**Calibration.** The paper does not report five parameters:
- the selective-pulse length (only "typical 80 ns");
- the electron T2 during the transfer (160-300 us);
- the NMR inhomogeneous width (0-15 kHz);
- the microwave B1 spread;
- the rf B1 spread.

A 720-point grid over these parameters was compared with the pair-averaged state fidelities and
the BB1 +X fidelity (sigma 0.007).

**Results** [N] (`figures/fig4_brown_reproduction.png`):
- **The measured process fidelity is reproduced.** The best fits give 0.877-0.884 against 0.88
  [M]. They use an 82 ns selective pulse, T2e of 160-200 us and a 7.5 kHz NMR width. The
  pattern is not reproduced in detail (chi2 22.5 for 4 points):
  - the model's X/Y fidelities are 0.012-0.019 too high;
  - its Z fidelity is 0.012 too low;
  - its BB1 gain is at most +0.006, against the measured +0.039.
- **Error budget** of the consistent fits (process fidelity regained if the mechanism is
  removed):
  - crosstalk to the other 15N line: 0.054;
  - electron T2 during the transfer: 0.041-0.048;
  - rf pulse errors: 0.006-0.012;
  - microwave pulse errors: 0.005-0.008;
  - second-order shifts and nuclear T2: below 0.001.
- **One pulse length matters.** At 88 ns the other line turns by exactly 4 pi, and the two-way
  fidelity rises from 0.84 (80 ns) to 0.93.
- **A single molecule** (no ensemble spreads) with an 88 ns pulse: two-way 0.939-0.950, so the
  one-way error is 2.5-3.1 % at Brown's 10 us rf pulses.

**What this changes:**
- **The Gate 0 "1.6-3 % floor" is confirmed** by the full model.
- **The Gate 0 split is withdrawn.** It put 38 % on the microwave pulses and 31-57 % on T2e, but
  the published data do not determine it.

## 5. NV-13C at 300 K with ab initio hyperfine tensors

**Method** (`alphaqchip.quantum_chemistry.nv_cluster`, `scripts/real_nv_hyperfine.py`):
- **Electronic structure:** NV- in an H-terminated C33H36N- cluster (C3v), UKS B3LYP with density
  fitting.
  - **Basis:** 6-31G* on carbons within 0.45 nm; cc-pCVDZ on N; 6-31G on H.
  - **Geometry:** ideal, unrelaxed.
  - **Checks:** <S^2> = 2.012; the spin integrates to 2.0000 on the grid.
- **Tensors:** the full tensor (Fermi contact + spin-dipolar) of every cluster atom comes from
  analytic integrals. Every lattice site out to 2.5 nm gets the dipolar field of the DFT spin
  density.

**Validation against Felton et al. 2009 [M]:**

| tensor | DFT | measured |
|---|---|---|
| first-shell 13C, contact A_iso | 206 MHz | 147 MHz (+41 %) |
| first-shell 13C, anisotropy b | 23.5 MHz | 25.8 MHz (-9 %) |
| 14N A_par / A_perp | -3.10 / -4.09 MHz | -2.14 / -2.70 MHz (x1.5) |

- **Reading:** signs and anisotropy are right. The contact terms are overestimated, as expected
  without the outward relaxation of the dangling-bond carbons.
- **The quantity that decides the no-go is A_perp.** It comes only from the anisotropic
  (dipolar) part, which agrees to 9 %.

**Limits of this cluster:**
- **15 % of the spin (0.31 of 2.0) sits on the capping hydrogens**, a small-cluster artefact.
- **The tensors are trusted only:**
  - up to 0.26 nm (cluster atoms);
  - beyond 0.6 nm (the dipolar field of the spin density).
- **0.26-0.6 nm is not resolved:** the integration point meets the caps' spin density and the
  site's own local spin is unknown.
- **The C85 cluster** that would resolve it ran out of memory on this 8 GB machine.
- **The contracted basis** gives contact densities ~10 % low at the cusp (tested on H).

**Results** [N] (`figures/fig5_nv_abinitio.png`):
- **The point dipole is ~100 % wrong at <= 0.3 nm** (contact dominates). It is 20-40 % wrong at
  0.6-0.7 nm and 3-7 % at 2.5 nm, mostly because the spin centroid sits on the dangling-bond
  carbons, not at the vacancy.
- **The 257 orbits Phases III-IV used:**
  - couplings change by a median +4 % (P10-P90: -16 to +19 %);
  - pair leakage changes by a median x1.11 (the 63 orbits matched to Phase III's table);
  - **still 0 of 257 pass at 300 K.**
- **59 near orbits (r < 0.7 nm), never examined before:**
  - 26 pass the interaction bound (unlimited control);
  - 4 of those are resolved, and they leak >= 0.094 per readout block at 3 T (>= 376x the
    budget);
  - 22 are unresolved.
- **Realistic control closes the near pairs regardless of their exact tensor:**
  - **The speed limit (estimate):** with the rf Rabi frequency limited to 20 kHz (the bound of
    the Phase IV control analysis), the protected subspace must be rotated out and back by the
    transverse hyperfine or the rf. That gives t >= 1 / (4 (A_perp + Omega_rf)).
  - **What a gate within budget then needs:** A_perp >= 136 kHz at 300 K.
  - **What such a pair leaks:** at least 37x the budget per block at 3 T, by the leakage law
    leak = c N (A_perp / gamma B)^2 fitted on the 257 computed pairs (c = 2.6-9.9). It would
    pass only above ~18 T.
  - **Caveat:** a protocol 4x faster than this estimate would reopen near pairs at 3 T.
- **E1 register (orbit 1478, 1.39 nm):**
  - A_zz rises 1.5-2 % and A_perp 5-6 % over the point dipole, robust to the cap artefact;
  - the predicted pair/single ratio moves by ~10 % (0.0093 -> ~0.010);
  - the frozen threshold (R + 3 sigma <= 0.1) is unaffected.
- **Possibly better E1 sites (model-dependent):**
  - three orbits at 0.73-0.81 nm have A_perp of 0.7-1.2 kHz (2-3 kHz without the cap spin),
    against the point dipole's 7-11 kHz;
  - their per-block leakage is 17-50x below Phase III's best;
  - this needs a larger cluster or a measurement before E1 site selection uses it.

**What this changes:**
- **The 300 K no-go for hyperfine-mediated gates on symmetric 13C pairs holds at <= 3 T**, but
  now rests on three things together: T1, the available rf power and the readout leakage. The
  interaction bound alone does not carry it.
- **The Phase IV wording must narrow.** "Rules out every symmetric pair for any local control"
  should become "for the 257 orbits beyond 0.7 nm".

## 6. What did not change, and the limits of these calculations

**Unchanged:**
- **Stages 1-5:** already superseded on 11 Oct by the exact multi-level simulation.
- **E1:** the protocol and the frozen criteria (`b19474b1...`).
- **Island machinery:** the Stim / Pauli QEC simulation, apart from its swap input.
- **The measured inputs.**

**Limits:**
- **DFT:**
  - small cluster, unrelaxed, B3LYP, contracted basis;
  - 15 % cap spin;
  - the 0.26-0.6 nm band is unresolved.
- **The swap model:**
  - uses the island's assumed noise (H1);
  - sets the 14N quadrupole to zero (unmeasured);
  - uses simple pulse shapes (no optimal control).
- **Brown 2011:** the calibration is not unique, because the paper does not report all pulse
  details.
- **Everything here is a model prediction.** Nothing is measured, and nothing is externally
  reviewed.

## Reproduction

| step | command | runtime (8-core laptop) | output |
|---|---|---|---|
| DFT | `PYTHONPATH=src python scripts/real_nv_hyperfine.py scf --radius 3.6 --tag c33_b3lyp_ideal` | ~15 min | `results/real_physics/nv_dft/` -> `data/nv_dft_c33_b3lyp.json` |
| NV no-go | `PYTHONPATH=src python scripts/real_nv_nogo.py --tag c33_b3lyp_ideal` | ~15 min | `data/nv_nogo_c33.json` |
| Brown calibration | `PYTHONPATH=src python scripts/real_swap_dynamics.py calibrate --workers 4` | ~40 min | `data/brown2011_calibration_grid.json` |
| Brown budget | `PYTHONPATH=src python scripts/real_swap_dynamics.py budget --workers 3` | ~10 min | `data/brown2011_budget.json` |
| island swap | `PYTHONPATH=src python scripts/real_island_swap.py designed` and `... scan` | ~5 min each | `data/island_swap_*.json` |
| island Lambda | `PYTHONPATH=src python scripts/real_island_lambda.py --workers 3` | ~25 min | `data/island_lambda_at_simulated_swap.json` |
| figures | `PYTHONPATH=src python scripts/real_physics_figures.py docs/real_physics/figures` | seconds | `figures/` |

Tests: `tests/unit/test_realphys.py` (6). They check the implementations (the point-dipole limit
of the tensor integrals, exact transfer without the second line, the synchronised pulse, the
rotating-wave model against exact integration, Bloch-Siegert scaling, the quasi-static average).
They do not check physical validity, which rests on the comparisons above.

Python 3.12.4, numpy 2.5.3, scipy 1.18.1, PySCF 2.14.0, Stim 1.16.0, pymatching 2.4.0.
