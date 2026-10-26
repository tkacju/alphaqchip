# Phase 3: ab initio parameter extraction (feasibility and a validated test)

**Question.** Can a first-principles calculation on this laptop supply the spin parameters the
evidence base is missing, above all for N@C₆₀ derivatives, well enough to screen chemical
modifications?

**Test.** A measured observable that any derivative screening would rely on: the isotropic ¹⁴N
hyperfine coupling.
- free N atom: 10.45 MHz (secondary reference, not verified this session);
- N@C₆₀: 15.68 MHz (the evidence record `nc60.15N.hyperfine`, 22 MHz, scaled by γ₁₄/γ₁₅).

Their ratio, 1.50, is the cage-induced enhancement.

**Method.** `scripts/rt_ab_initio.py` (PySCF 2.14, UKS, density fitting, quartet):
- A_iso is the Fermi-contact term from the spin density at the nucleus, because PySCF here has no
  property module;
- C₆₀ is the Ih cage with gas-phase bond lengths 1.458 / 1.401 Å (radius 3.56 Å), not optimised;
- no T1 or T2 is inferred from any of this.

**Results** (`results/rt_program/ab_initio.json`; times are 8-core laptop wall clock):

| system | C basis | N basis | functional | grid | A_iso(¹⁴N) (MHz) | cage/atom, same basis |
|---|---|---|---|---|---|---|
| N atom | — | cc-pCVDZ / TZ / QZ | B3LYP | 4 | −2.96 / 7.02 / 9.36 | |
| N atom | — | uncontracted cc-pCVTZ / QZ | B3LYP | 4 | 8.14 / 9.50 | |
| N atom | — | uncontracted cc-pCVTZ / QZ | PBE0 | 4 | 0.07 / 1.16 | |
| N@C₆₀ | def2-SVP | cc-pCVDZ | B3LYP | 3 | −1.79 | 0.60 |
| N@C₆₀ | def2-SVP | cc-pCVTZ | B3LYP | 3 | 7.27 | 1.04 |
| N@C₆₀ | def2-SVP | uncontracted cc-pCVTZ | B3LYP | 3 | 7.94 | 0.98 |
| N@C₆₀ | def2-SVP | uncontracted cc-pCVQZ | B3LYP | 3 | 8.78 | 0.92 |
| N@C₆₀ | def2-SVP | uncontracted cc-pCVTZ | B3LYP | **5** | 7.96 | 0.98 |
| N@C₆₀ | **cc-pVDZ** | uncontracted cc-pCVTZ | B3LYP | 3 | 7.77 | 0.96 |
| N@C₆₀ | def2-SVP | uncontracted cc-pCVTZ | **PBE0** | 3 | 0.84 | — |
| **measured** | | | | | **15.68** (atom 10.45) | **1.50** |

**Convergence checks:**
- Nitrogen core-valence basis: the dominant numerical factor. The sign is wrong at DZ;
  uncontracted TZ to QZ still moves the result by +11 %.
- Integration grid: +0.2 % from level 3 to 5.
- Carbon basis: −2 % from def2-SVP to cc-pVDZ.
- ⟨S²⟩ = 3.753 against 3.75 exact: no spin contamination.

**Method error, not numerical error.**
- The functional changes the answer by a factor of 9 (B3LYP 7.9 MHz, PBE0 0.8 MHz at the same
  basis).
- Converged B3LYP misses the free atom by −9 %. It also predicts no cage enhancement (ratio
  0.92–1.04), where the measured ratio is 1.50.
- This repeats the 2026-10-07 result (BHandHLYP/def2-SVP: ratio 1.09) with a much larger
  nitrogen basis. The basis is therefore not the cause.

**Conclusion.** Not validated.
- At this level (Gaussian all-electron hybrid DFT, a fixed cage), a calculation cannot predict
  how a cage or a derivative changes the nitrogen spin density, let alone a static splitting of
  a few MHz.
- The program keeps measured values only. No ab initio number enters any verdict.

**What would be needed:**
- PAW or GIPAW periodic calculations, plus vibrational averaging over the cage, or correlated
  wave-function methods on the N@C₆₀ unit; this needs HPC.
- Validation first against the measured 1.50 enhancement, before any derivative is screened.
- Quantum ESPRESSO and GPAW are not installed here, so periodic defect calculations (NV,
  divacancy hyperfine and ZFS tensors) were not run.
