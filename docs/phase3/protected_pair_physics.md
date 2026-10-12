# Protected 13C pairs at 300 K: physics, readout model and lattice sites (Phase III, A1 / A3 / A5)

Date: 2026-10-12. Branch `phase3-closed-loop` (stacked on PR #14).

**Code:**
- `alphaqchip.phase3.nv_optics` (optical cycle, exact averaged channel);
- `alphaqchip.phase3.lattice_pairs` (sites, C3v orbits, yield).

**Data:**
- `docs/phase3/data/optics_validation.json`;
- `pair_memory.json`;
- `pair_gates.json` (storage rows).

**Tags:**
- [M] measured (evidence record);
- [D] derived (analytic);
- [N] numerical prediction;
- [C] calibration;
- [A] assumption;
- [—] missing evidence.

## 1. The protected-pair Hamiltonian and its noise projection

Two 13C (I = 1/2) coupled to the NV electron (S = 1, quantised along the NV axis z), in a field
B b:

H = sum_k [ -gamma_C B (b . I_k) + m(t) (A_k . I_k) ] + H_nn

- **m(t)** is the electron projection. It is classical during optical cycling: 0 or ±1 in the
  NV- triplet, ±chi_es in the excited state, 0 in the singlet, and ±chi_0/2 in NV0 along b.
- **A_k** = (A_zx, A_zy, A_zz)_k is the hyperfine row.
- **H_nn** is the 13C-13C dipolar coupling (7.6 Hz at 1 nm) [D].

**Encoding:** |0_L> = |01>, |1_L> = |10>. Projected on this subspace, the electron-induced
noise splits three ways [D]:

| term | on the code space | consequence |
|---|---|---|
| m(t) (A_zz,1 I_z1 + A_zz,2 I_z2) | (m(t)/2) (A_zz,1 - A_zz,2) Z_L | logical dephasing reduced by (dA_zz / A_zz)^2; zero for a symmetric pair |
| m(t) (A_zx,k I_x,k + A_zy,k I_y,k) | maps \|01>, \|10> to \|00>, \|11> | **leakage out of the code space; no protection** |
| second order: m^2 A_perp,k^2 / (2 gamma B) | logical Z_L proportional to A_perp,1^2 - A_perp,2^2 | zero for a symmetric pair; ≤ 10 Hz for the accidental pairs below |
| H_nn flip-flop (resonant in mS = 0) | a logical X_L rotation (deterministic) | calibratable; becomes random only through the electron dwell (second order) |

The simple model H_noise = delta(t)(A1 I_z1 + A2 I_z2) captures only the first row. The
second row, depolarisation driven by A_perp, is what limits the pair in practice (§4).

## 2. The explicit optical readout model (A3)

**Model:**
- 10 classical electronic levels: NV- ground and excited mS = 0, -1, +1 kept separate; the
  singlet; NV0 ground ±1/2; NV0 excited.
- Robledo 2011 rates at 300 K [M].
- Ground-state spin-lattice relaxation: T1 = 1/(3 Omega), gamma/Omega = 2 [M].
- Two-photon ionisation and recombination ∝ excitation, with recombination fixed by the NV-
  steady state 0.753 (Hopper 2020) [M].
- Photon emission rates per level.

The averaged nuclear channel comes from the exact hybrid master equation over (level ⊗ nuclear
density matrix), with size 10 · 4^n. There is no Gaussian or fixed-variance assumption.

**Validation:**

| check | measured | model | status |
|---|---|---|---|
| independent method: Gillespie trajectories with exact nuclear propagation (3000 per point) | — | coherence 0.99873 vs 0.99875; leakage 1.27e-3 vs 1.25e-3 | pass (method) |
| Phase II scalar model (charge states and relaxation off) | — | equal to within 1e-5 to 1e-3 in coherence (ms = +1 now separate from -1) | pass (A0 reproduction) |
| NV- fraction under green light | 0.753 [M] | 0.753 | by construction |
| spin polarisation (50/us excitation) | ~0.8-0.9 (literature range) | 0.817 | consistent |
| Maurer 2012 dark T2* of a 2.66 kHz 13C | 8.2 ± 1.3 ms [M] | 7.5 ms with T1 = 1/(2 Omega); 11.2 ms with 1/(3 Omega) | pass with the 1/(2 Omega) convention |
| Maurer 2012 illuminated T2* at 10 mW | 0.53 ± 0.14 s [M] | reproduced at k = 2.2-2.5e7 /s, nearly independent of the NV0 spin-flip rate (1e7-1e10) and the ionisation ratio | **calibration** [C] |
| T2* power scaling | "almost linearly" [M] | T2* ∝ P^1.2-1.3 | consistent |
| Unden 2016: 50 kHz 13C after 20 resets | ~0.95 [M] | 0.954 at k = 1e7; 0.994 at 5e7 | pass at k ~ 1e7; Phase II (5e7) underestimated back-action |
| Dréau 2013: readout-13C T1 under readout | 2.4 / 1.5 s [M] | requires A_perp ≈ 5-8 kHz for that nucleus (A_perp not reported) | plausibility only [—] |

**Readout pulse design matters.** At k ≈ 1e7 a 300 ns laser pulse often fails to repump the
electron, leaving it in ms = -1 for microseconds. That dephases a single data nucleus heavily.
All memory results below use repolarising blocks: 1 us MW + 1 us laser + 0.5 us wait, at
k = 2.5e7 / 5e7 / 1e8.

**Not in the evidence** [A, bracketed]:
- the excited-state and NV0 hyperfine of distant 13C (chi_es, chi_0; default 1);
- the NV0 spin-flip rate;
- the ionisation ratio.

The memory results vary by less than 10 % across them, because leakage through A_perp
dominates.

## 3. Real lattice sites (A5)

**Sites:**
- 11,268 carbon sites within 2.5 nm, r ≥ 0.7 nm (the point-dipole validity limit; Fermi
  contact neglected [A]);
- 2,082 C3v orbits (sizes 1 / 3 / 6), with couplings exactly equal within each orbit [D];
- 257 orbits in the data window (|A_zz| 5-60 kHz, A_perp ≥ 5 kHz).

| quantity (natural abundance, 1.1 % 13C) | value |
|---|---|
| expected symmetric (same-orbit) pairs per NV in the data window | 0.34 [N] |
| NVs with ≥ 1 / ≥ 2 / ≥ 3 symmetric pairs (Monte Carlo, 4000 NVs) | 27.6 % / 4.9 % / 0.5 % [N] |
| near pairs, \|dA_zz\| ≤ 2 kHz, any orbits | 76,089 site pairs (2,883 same-orbit); some are present in 98 % of NVs [N] |

**Accidental pairs** come from different orbits with point-dipole \|dA_zz\| ≤ 0.5 kHz and an
A_perp contrast ≥ 1.25. Their point-dipole dA (0.1-2 Hz) is an artefact: the true dA from the
spin-density distribution is ~0.1-1 kHz [A]. They are therefore evaluated with dA = 0.3 kHz
imposed.

## 4. Memory under repeated optical readout (Q1)

Per readout block, the single member and the pair are compared at the same sites, field,
excitation and repetitions (`pair_memory.json`; both readout branches averaged).

| field | repetitions | single 13C loss, median (257 orbits) | pair loss, median | pair loss, best sites | pair loss that is leakage |
|---|---|---|---|---|---|
| 0.2 T | 200 | 0.38 | 8.9e-3 | 7.3e-4 | ~100 % |
| 0.5 T | 200 | 0.38 | 3.4e-3 | 2.8e-4 | ~100 % |
| 0.5 T | 2000 | 0.94 | 3.4e-2 | 2.8e-3 | 99 % |
| 0.5 T | 20000 | 1.0 | 0.27 | 2.7e-2 | 90 % |
| 1.0 T | 200 | 0.37 | 1.1e-3 | 9.3e-5 | ~100 % |
| 1.0 T | 2000 | 0.94 | 1.2e-2 | 9.6e-4 | 100 % |

These are at k = 5e7. The ranges at 2.5e7 and 1e8 are within ±25 %.

**Findings [N]:**
1. **A protected pair preserves a quantum state through repeated readout; a single nucleus
   does not.** The dephasing (A_zz) channel is suppressed 100-1000x.
2. **What remains is leakage**: A_perp-driven depolarisation of each member. It grows linearly
   with repetitions and falls as 1/B^2 (by (A_perp / gamma B)^2). The best sites have small
   A_perp (5 kHz at A_zz 6 kHz).
3. **Accidental pairs** (dA = 0.3 kHz, 0.5 T, 200 repetitions) have a median loss of 3.1e-3,
   the same as symmetric pairs. Leakage dominates, so the residual dA hardly matters.

**Storage under continuous green light** (the Maurer protocol: 0.5 T, k = 2.2e7, no 13C
bath):
- the pair's 1/e time is 0.3-1.0 s for small-A_perp sites, against 0.03-0.11 s for the single
  member;
- for A_perp ≥ 25 kHz the pair is no better, because leakage dominates (`pair_gates.json`).

The measured best unencoded memory is Maurer's 2.66 kHz nucleus with RF decoupling (F = 0.87 at
1 s [M]). It is more weakly coupled than any usable data site.

## 5. Corrected scope

- **The Phase II what-if** ("back-action variance x0.1 via protected pairs") is reproduced for
  A_perp = 0 but is incomplete. A_perp leakage, which the pair does not protect, sets the
  floor. Pair suppression is 100-1000x for dephasing and about 1x for depolarisation.
- **Protection does not transfer as a single "10x / 100x" factor.** It depends on the site
  (A_perp), the field (1/B^2) and the readout load (repetitions per block).
