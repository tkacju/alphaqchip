# SiC benchmarks (Phase II, Task 2)

Date: 2026-10-12. Branch `phase2-discovery`.

**Sources, both read in full:**
- **Hu et al., Nat. Commun. 15, 10256 (2024)**, doi 10.1038/s41467-024-54606-2, full text via
  Europe PMC. PL6 in 200 nm SiC-on-insulator films and waveguides, with a first-shell 13C
  register.
- **Ren et al., Phys. Rev. Lett. 137, 100803 (2026)**, doi 10.1103/454t-n78h, full text of
  arXiv:2609.13744v1. A shallow PL6 with two 29Si nuclei. The Supplemental Material (full
  hyperfine tensors, this centre's T1 and Hahn T2, gate details) was not retrieved. Every
  quantity that lives only there is marked "unmeasured here".

**Records:** `configs/evidence/sic.yaml` (ids `sic.pl6.*`).

**Benchmark:**
- config: `configs/phase2/sic_pl6_register.yaml`;
- model: `alphaqchip.phase2.sic`;
- script: `scripts/phase2_sic_benchmark.py` → `docs/phase2/data/sic_benchmark.json`.

## 1. Assignment: established vs tentative

| statement | status | source |
|---|---|---|
| PL6 is an S = 1 colour centre in 4H-SiC: ZPL ≈ 1038 nm, D ≈ 1351 MHz, optically addressable as a single centre at 295 K | established | Li 2022; Ren 2026 |
| D = 1340.4 ± 1.3 MHz and E = 6.95 ± 1.82 MHz in a strained 200 nm film | measured (film strain) | Hu 2024 |
| microscopic structure: "believed to be situated within stacking faults" (Hu 2024, citing Ivády 2019); modified divacancy (cited by Ren 2026) | tentative | `sic.pl6.assignment` |
| PL6 numbers apply to the bulk neutral divacancies hh/kk/hk/kh (PL1-PL4) | not assumed anywhere | Section 6 |

## 2. Hamiltonians as extracted

The electron (S = 1, qubit in m_s = {0, -1}) and its nuclei (I = 1/2):

H = D S_z^2 + E (S_x^2 - S_y^2) + gamma_e B S_z + sum_k [A_zz,k S_z I_z,k + A_perp,k (S_x I_x,k + S_y I_y,k) - gamma_n,k B I_z,k]

| register | B | nuclei | A_zz (MHz) | A_perp (MHz) | source |
|---|---|---|---|---|---|
| Ren 2026: shallow PL6 (~15 nm, N2+ implant) | 33 mT along c | n1: 29Si, SiIIb | 9.6 (ODNMR 9.18) | unmeasured here (SM) | `sic.pl6.29Si.SiIIb.A_par` |
| | | n2: 29Si, SiIIa | 12.5 (ODNMR 12.16) | unmeasured here (SM) | `sic.pl6.29Si.SiIIa.A_par` |
| Ren 2026: heteronuclear variant | 33 mT | 13C (CII) | 6.4 | unmeasured here | `sic.pl6.swap_storage.lifetime` |
| Hu 2024: PL6 B (film) | ~47.8 mT (near GSLAC) | first-shell 13C | 56.5 ± 0.2 | A_xx = A_yy = 93.1 ± 0.3 | `sic.pl6.13C_first_shell.A_par` |

Nuclear-nuclear coupling is negligible at 330 G (Ren 2026, text). The Hu register needs the
field near the ground-state level anticrossing for its dynamic nuclear polarisation.

## 3. Coherences, gates, errors and readout

| quantity | value | system | record |
|---|---|---|---|
| T1 (electron) | 149.1 ± 12.4 us | bulk, Li 2022 | `sic.pl6.T1.rt` |
| | 146 ± 44 us / 188 ± 43 us | film / waveguide, Hu 2024 | `sic.pl6.sicoi.T1`, `sic.pl6.waveguide.T1` |
| | 85 us / 3.9 us | ~2 nm below an alkene / oxide surface, Li 2025 | `sic.pl6.nearsurface.T1` |
| T2 Hahn (electron) | 23.2 ± 2.5 us (bulk); 4.62 ± 1.65 us (film) | Li 2022; Hu 2024 | `sic.pl6.T2_hahn.rt`, `sic.pl6.sicoi.T2_hahn` |
| T2* (electron) | 463 ± 35 ns (bulk); 1.75 ± 0.29 us (Ren centre) | | `sic.pl6.T2_star.rt`, `sic.pl6.shallow.T2_star` |
| T2* (29Si n2) | 359 ± 69 us (electron state not stated) | Ren 2026 | `sic.pl6.29Si.T2_star` |
| T2* (first-shell 13C) | 13 ± 4 us (electron in -1) | Hu 2024 | `sic.pl6.13C_first_shell.A_par` |
| 13C initialisation | 0.98 ± 0.04 (0.99 ± 0.01 in the waveguide) | DNP near the GSLAC | `sic.pl6.13C.init` |
| electron-13C Bell fidelity | 0.89 (0.88 waveguide), no uncertainty quoted | Hu 2024 | `sic.pl6.13C.bell` |
| electron-n1 Bell fidelity / coherence | 0.945 ± 0.015 / 1.06 ± 0.05 us | Ren 2026 | `sic.pl6.en_bell` |
| GHZ fidelity / coherence | 0.89 ± 0.04 / 0.75 ± 0.07 us | Ren 2026 | `sic.pl6.ghz` |
| n1-n2 Bell fidelity / coherence | 0.94 ± 0.02 / 296 ± 21 us | Ren 2026 | `sic.pl6.29Si.bell` |
| entanglement moved to the nuclear memory by SWAP | stored-state fidelity 0.925 ± 0.025; lifetime 244 ± 17 us (vs 1.06 us before) | Ren 2026 | `sic.pl6.swap_storage(.lifetime)` |
| heteronuclear (29Si-13C) storage | 0.93 ± 0.02 → 0.91 ± 0.015; 1.08 ± 0.09 us → 196 ± 15 us | Ren 2026 | `sic.pl6.swap_storage.lifetime` |
| registers with >= 2 strongly coupled nuclei | > 10 % of 200 shallow centres | survey | `sic.pl6.survey.registers` |
| readout | photon counting, ~30 % ODMR contrast, ~1e7 repetitions per point; no single-shot or QND readout at 295 K | both | `sic.pl6.readout.averaged`, `sic.single_shot_readout.rt` |

**Gate sequences (Ren 2026, main text):**
- an electron controlled phase plus a nuclear pi/2 gives a nuclear CNOT;
- a strong-coupling SWAP moves electron-nuclear entanglement into the n1-n2 pair;
- full state tomography is done with averaged readout.

Gate error budgets per operation are in the Supplemental Material and were not used. The
fidelities above are state fidelities: preparation, gates and averaged tomography together.

## 4. The benchmark model and what it reproduces

**Model** (`alphaqchip.phase2.sic.PL6Register`):
- the exact 12-level Lindblad dynamics: S = 1 plus two 29Si;
- the measured D, B and A_zz, with A_perp = 0 (unknown);
- electron relaxation 0 <-> ±1 at Omega and -1 <-> +1 at gamma, with the T1 convention
  T1 = 1 / (3 Omega) as an assumption;
- quasi-static electron dephasing from this centre's T2* (21-point Gauss-Hermite).

Target: each measured coherence time within 2 sigma.

| state | measured | model | result |
|---|---|---|---|
| electron-n1 Bell (\|000> + \|110>) | 1.06 ± 0.05 us | 1.74 us | **not reproduced** (measured / model = 0.61) |
| GHZ (\|001> + \|110>) | 0.75 ± 0.07 us | 1.74 us | **not reproduced** (0.43) |
| n1-n2 Bell, electron in -1 | 296 ± 21 us | 3 T1 / (1 + r) | reproduced for r = 0.30-0.76 (T1 = 146-149 us) or 0.67-1.22 (T1 = 188 us) |
| stored Bell after the SWAP, electron in -1 | 244 ± 17 us | 3 T1 / (1 + r) | reproduced for r = 0.58-1.13 (T1 = 146-149 us) or 1.03-1.69 (T1 = 188 us) |

**Joint fit.** One r reproduces both nuclear numbers: r ≈ 0.6-0.76 (T1 = 146-149 us) or
1.03-1.22 (T1 = 188 us). For comparison, the NV's r is 2.1-2.6 (Cambria 2023).

**Interpretation:**
1. **The nuclear-memory physics is consistent with the slow-jump model** (no-go audit item 1).
   Each electron jump out of m_s = -1 changes the n1-n2 precession by (A1 - A2) Δm_s =
   2.9 MHz, which scrambles the stored phase. This is a consistency check with one fitted
   parameter, not an independent validation.
2. **The electron-involving coherences are 1.6-2.3x shorter than this centre's T2* predicts.**
   A dephasing mechanism of the entangled states is missing from the model. Candidates:
   - pulse errors and inhomogeneity during preparation;
   - nuclear-state-dependent detuning noise;
   - a different fit form.

   These cannot be distinguished without the Supplemental Material. Consequence: modelled
   electron-involving gate errors are optimistic. This does not change candidate A's verdict,
   which fails earlier (Section 5).
3. **Discriminating prediction.** Park the electron in m_s = 0 instead of -1. The model
   predicts 1.5 T1 = 219-282 us for any r, and the ratio tau(-1) / tau(0) = 2 / (1 + r) gives
   r directly. With the fitted r this ratio is 0.9-1.25. Measuring both lifetimes to ±7 %
   fixes r to about ±0.2. This needs the existing register only.

## 5. Consequences for candidate A (a room-temperature PL6 QEC register)

Data: `candidates_ab.json`, `candidates_ab_grid.json`, `archsearch.json`.

| design | logical error per round | matched physical memory | verdict |
|---|---|---|---|
| strong-coupling data (the demonstrated register), PL6 back-action unknown → zero (PR #12 choice) | 1.8-2.8e-4 per 12 us | 0.025 (stored Bell) | **conditional and unphysical:** zero back-action is impossible for MHz-coupled data (filter F1) |
| strong-coupling data, NV optical-cycle back-action as a labelled proxy | saturated (0.5) at 1, 30 or 300 readout repetitions | | fails |
| weak-coupling data (20 kHz; not demonstrated in PL6 at 295 K), NV proxy, 100x collection, improved initialisation, +1 decoupling (all what-ifs) | 0.98 % per 2.76 ms (phase-flip-3); 12 % per 5.83 ms ([[5,1,3]]) | 0.068 % / 0.14 % (illuminated 13C, Maurer 2012) | fails: margin 0.069 (vs 0.207 for the NV) |

**Why PL6 trails the NV at 295 K.** In the weak-coupling design the electron's T1 (149 us vs
5.4 ms) sets how often a dark-time jump hits the data. PL6 nuclear spins are read only by
averaged ODNMR. Single-shot (QND) readout at room temperature has not been demonstrated, so
every PL6 readout parameter is a what-if.

**What the SiC data do support** is a near-term memory milestone, not a QEC register:
- room-temperature e-n entanglement and its transfer into a 0.24-0.30 ms nuclear memory;
- a > 10 % yield of two-nucleus registers.

The milestone and its falsification test are in `prototype_specifications.md`.

## 6. Neutral divacancies, kept separate

No PL6 number is transferred to the bulk divacancies (hh, kk, hk, kh; PL1-PL4), and the
reverse.

| statement | status | record |
|---|---|---|
| room-temperature coherent control of SiC defect ensembles (Koehl 2011) | measured, ensembles; which types persist to 300 K not verified from the full text | `sic.divacancy.rt_control` |
| room-temperature ensemble e-n Bell states, 0.88 ± 0.07 (Klimov 2015) | measured, ensembles; defect identity not verified | `sic.divacancy.ensemble_bell` |
| single-shot readout of a single divacancy at room temperature | **none demonstrated** (cryogenic only) | `sic.single_shot_readout.rt` |

**Cryogenic divacancies** have single-shot readout and long-lived nuclear registers in the
literature. They are a comparator for the 5-10 K target, not a room-temperature candidate. No
cryogenic divacancy record was added in Phase II, so the evidence base does not support a
quantitative comparison.

## 7. Regression tests

`tests/unit/test_phase2.py`:
- the config loads, and every target has an evidence record id present in
  `configs/evidence/sic.yaml`;
- `PL6Register` gives exactly 3 T1 / (1 + r) for the nuclear Bell state (electron in -1) and
  1.5 T1 in m_s = 0 (slow-jump limit, A_perp = 0);
- the electron-involving coherence equals T2* in the model (Gaussian 1/e). This records the
  known mismatch with the measured 1.06 / 0.75 us as a test fixture, so a later model change
  that closes it is visible.

These tests establish implementation consistency, not physical validity.
