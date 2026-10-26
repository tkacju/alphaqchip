# Alternatives to the 77 K NV–fullerene network (discovery round)

Date: 2026-10-25
Plan: `docs/plans/2026-10-25_alternatives-discovery.md`
Baseline: `outputs/2026-10-25_ln2-quantum-processor-go-plan.md`, sections 11–13.
Data and scripts: `outputs/2026-10-25_alternatives-discovery/`

**Inputs**
- **arXiv API:** 11 topic queries, 159 records.
- **Zenodo API:** 4 queries, 80 records.
- **Materials Project API:** 2,724 wide-gap, stable, non-magnetic light-element materials, 538 of them with elastic data.
- **DARPA QBI:** the 7 Oct 2026 announcement.
- **The pasted e-mail.**

**Scoring**
- The PR #19 link and cell models, reused unchanged. The scan reproduces the #19 link errors exactly (max difference 0).
- The Kanai 2022 nuclear-bath law.

**Number tags**
- [M] measured, with a reference.
- [N] computed in this round (`wire_and_coupling_scan.py`).
- [A] assumption.

2025–26 preprints are read at abstract level unless stated. Nothing here is measured for this project.

## Three-line summary

1. **The strongest alternative is a readout change, not a new material.**
   - Electrode ("photoelectric") readout of single NVs reaches a state fidelity of 0.995 ± 0.006 [M].
   - If electrodes can address cells 10–25 nm apart, neighbouring NV cells can couple directly and no wires are needed.
   - The gate error at 77 K would then be ≤ 5×10⁻⁴ [N].
   - This removes three limits at once: the wire temperature cap, the readout pitch and the ordered chains.
   - Not yet shown: nanometre-pitch addressing, fast readout, and operation at 77 K.
2. **If wires stay, two wires beat N@C₆₀ chains:**
   - disorder-tolerant nitrogen spin chains inside the diamond (Yao et al. 2012, which is also prior art for our whole architecture);
   - crystalline organic frameworks (COF radicals: T₁ > 300 µs at 298 K, against 174 µs for N@C₆₀). Their own hydrogen limits coherence to ~0.15–0.21 ms even when deuterated, so only short, dense wires work at room temperature.
3. **No other material beats diamond, and two limits have no ready fix.**
   - The Materials Project screen finds no host material better than diamond. SiC is the only other stiff, isotope-purifiable host and the best plan-B platform: wafer-scale chips, electrical readout, integrated photonics.
   - Speed and warm chip-to-chip links have no ready alternative.
   - DARPA QBI is a benchmark, not an entry point. The e-mail is laser marketing.

**One correction to the baseline (section 4).**
- The #19 link budget assumes a 2 ms nuclear bath for a "deuterated matrix". The Kanai law gives about 2 ms only for a carbon-only host such as solid C₆₀.
- In a deuterated organic host the bath is 10–50× shorter, and 100 nm links fail even at 77 K.
- The requirement becomes: N@C₆₀ chains in a carbon-only host.

## 1. The five limits and the best alternative for each

| # | limit (go-plan §12–13) | best alternative found | what it changes | evidence | confidence |
|---|---|---|---|---|---|
| 1 | ~220 K cap from the N@C₆₀ links | **(a)** no wires: direct NV–NV gates; **(b)** COF radical wires | (a) the cap becomes the NV cells' own: 160–272 K at 1 T; ≥ 295 K needs ~100× brighter readout at 3 T [N]. (b) a 50 nm wire at 2 nm pitch has 5.5 % error at 295 K, against 9.5 % for N@C₆₀ [N] | (a) model; RT NV–NV entanglement at 25 nm [M]. (b) one preprint, ensemble T₁ only | Medium-Low |
| 2 | 60–300 µs rounds | none removes it; electrode readout could be the "10× brighter readout" lever of go-plan §11 | same dial as §11 | photocurrent delays currently slow electrode readout [M] | Low |
| 3 | optical readout cannot resolve cells < ~300 nm apart | electrode readout through nanoelectrodes; frequency (field-gradient) addressing | dense arrays become addressable; enables (1a) | single-NV electrode readout [M]; nm pitch is a stated goal only | Medium-Low |
| 4 | no chip-to-chip link above ~10 K | **(a)** bigger chips (SiC wafers); **(b)** warm photonic interface (narrowband hBN spin emitters) | (a) one chip = one wafer; (b) optical links at 77 K if the photons are indistinguishable | (a) industry [A]; (b) two papers, one emitter type | Low |
| 5 | ordered chains do not exist | **(a)** disorder-tolerant transfer over implanted nitrogen chains; **(b)** reticular chemistry (COFs) | (a) no ordering needed, but links take 1.5–12 ms; (b) order and the ABAB pattern made by synthesis | (a) design paper and standard implantation; (b) chemistry exists, use as a spin bus untested | Medium-Low |

## 2. Ranked alternatives

Ranking = (limits removed) × (evidence) ÷ (cost of the first test).

### A. Electrode readout and wire-less dense NV cells (rank 1)

**What.**
- Read the NV spin as a photocurrent instead of photons.
- Address cells 10–25 nm apart, either with nanoelectrodes or by giving each cell its own resonance frequency in a field gradient.
- Couple neighbours directly through the magnetic dipole interaction, with no wires.

**Evidence.**
- Single-NV state tomography with electrode readout gives fidelity 0.995 ± 0.006, comparable to simultaneous optical readout [M, [arXiv:2603.16502](https://arxiv.org/abs/2603.16502), Carmans, Petrov & Nesládek].
  - The abstract names few-nm single-spin readout as the goal, not a result.
  - Photocurrent delays slow the tomography.
  - The temperature is not stated in the abstract.
- Electrode readout and Ramsey interferometry of single, shallow (~10 nm) implanted NVs under overgrown diamond, which matters for placed cells [M, [arXiv:2607.15869](https://arxiv.org/abs/2607.15869)].
- Spin stored as trapped charge at a diamond–metal junction and read on demand (single NVs) [M, [arXiv:2510.25619](https://arxiv.org/abs/2510.25619)].
- First single-NV photoelectric imaging and spin readout at room temperature [M, Siyushev et al., Science 2019].
- Room-temperature entanglement of two NVs ~25 nm apart through direct dipolar coupling, F = 0.67 ± 0.04 [M, Dolde et al., Nat. Phys. 9, 139 (2013), [arXiv:1212.2804](https://arxiv.org/abs/1212.2804)].
- NV T₂ ≈ 0.6 s at 77 K with dynamical decoupling (ensemble) [M, Bar-Gill et al., [Nat. Commun. 4, 1743 (2013)](https://doi.org/10.1038/ncomms2771)].

**Numbers** [N] (gate time 1/J, J = 52 MHz·nm³ / r³, the #19 convention):

| NV–NV distance | coupling | gate | error, 77 K (T₂ 0.6 s) | error, 295 K (T₂ 1 ms [A]) | error, 295 K (T₂ = 2 T₁ = 11 ms, upper bound) |
|---|---|---|---|---|---|
| 5 nm | 416 kHz | 2.4 µs | 4×10⁻⁶ | 2.4×10⁻³ | 2.1×10⁻⁴ |
| 10 nm | 52 kHz | 19 µs | 3×10⁻⁵ | 1.9×10⁻² | 1.7×10⁻³ |
| 15 nm | 15 kHz | 65 µs | 1×10⁻⁴ | 6×10⁻² | 5.7×10⁻³ |
| 25 nm | 3.3 kHz | 300 µs | 5×10⁻⁴ | 0.26 | 2.6×10⁻² |

**Reading.**
- At 77 K any pitch up to 25 nm is far below the 0.82–1 % thresholds.
- At room temperature the pitch must be ≤ ~7.5 nm (T₂ 1 ms) or ≤ ~15 nm (T₂ at its upper bound).

**Fixes and costs.**
- **Fixes:** limit 1 (no wire cap), limit 3 (addressing) and limit 5 (no chains).
- **Moves a problem:** the ordering problem becomes placement, i.e. NV pairs 10–25 nm apart with good yield. That is not shown at scale; NV formation from implanted nitrogen is inefficient [A].
- **Does not fix:** limits 2 (speed) and 4 (chip-to-chip links).

**Open risks.**
- Electrode readout at 77 K has not been shown; all demonstrations found are at room temperature.
- Readout speed.
- Crosstalk between electrodes at 10–25 nm pitch.

**First test** [Reversible]. Talk to Miloš Nesládek's group, which holds joint Hasselt University and CTU Prague (Kladno) appointments ([2026 talk](https://www.lasphys.com/workshops/book-of-abstracts/2026/talks/4097.html), [CTU thesis](https://www.fbmi.cvut.cz/sites/default/files/2024-07/SOUCEK_disertationV04final.pdf)). Ask three questions:
1. Does electrode readout work at 77 K?
2. What is the smallest electrode pitch that resolves two NVs?
3. How long does one readout shot take?

Their talk claims ~0.999 electrical readout fidelity. That is a conference claim, unverified.

**IP.** Dense arrays read by electrodes are this community's published goal, so the concept is not ours to patent.

### B. Disorder-tolerant dark-spin-chain links inside the diamond (rank 2)

**What.**
- NV registers 100–500 nm apart, connected by chains of implanted nitrogen (P1) spins ~16–20 nm apart.
- Transfer protocols that tolerate irregular spacing.
- The design needs an NV T₁ of ≳ 100 ms [M, Yao et al., [Nat. Commun. 3, 800 (2012)](https://doi.org/10.1038/ncomms1788): "optically un-addressable 'dark' spin chain data bus"].

**Prior art.** This is our architecture (NV cells plus spin-chain wires) with nitrogen chains in place of N@C₆₀. Every novelty or IP statement must cite it.

**Numbers** [N, #19 timing convention].
- One link takes 1.5–2.3 ms over 100 nm and 7.4–11.5 ms over 500 nm. N@C₆₀ chains take 12–52 µs.
- The chain spins need T₂ ≥ 14–22 ms (100 nm) or 70–110 ms (500 nm) for a 10 % link error.
- NV T₁ is 10 s at 77 K, 0.11 s at 150 K and 28 ms at 200 K [M-based, Cambria 2023 fit]. The ≥ 100 ms condition therefore holds up to ~150 K.

**Fixes and costs.**
- **Fixes:** limit 5 (no ordering, no chemistry). It also relaxes limit 3, because 500 nm wires let optical readout keep its 300 nm pitch.
- **Costs:**
  - Links are ~30–100× slower than N@C₆₀ chains of the same length, so they must be made ahead of time and parked in the nuclear memories.
  - Temperature cap ~150 K.
  - The P1 coherence at 77 K is unknown.

**First test** [Reversible]. Find or measure the P1 electron T₁ and T₂ at 77 K in ¹²C diamond, using double electron–electron resonance (DEER) on NV–P1 pairs. A T₂ ≥ ~20 ms closes a 100 nm link.

### C. Reticular (COF) radical wires (rank 3)

**What.**
- Covalent organic frameworks: crystalline porous polymers that hold stable radicals.
- Order comes from the synthesis.
- Two different building blocks can alternate, which gives the ABAB pattern that globally driven wires need. That pattern is very hard to make with N@C₆₀ and P@C₆₀.

**Evidence.**
- T₁ > 300 µs at 298 K in COF-5 and COF-108 (boronate esters, semiquinone-like radicals) [M, ensemble, [arXiv:2506.03529](https://arxiv.org/abs/2506.03529)].
- Dynamical decoupling improves coherence and resolves ¹H, ¹¹B and ¹³C at room temperature.
- The abstract gives no T₂, radical density or site order.

**Numbers** [N].
- The room-temperature wire spec, i.e. the T₁ needed at 295 K, is in section 3.
- With the COF T₁ lower bound, the same T^2.2 law as N@C₆₀ [A] and a 2 ms bath, the maximum temperature at 10 % error rises:
  - 100 nm at 2 nm pitch: 221 → 286 K;
  - 50 nm at 3 nm pitch: 210 → 271 K;
  - 100 nm at 3 nm pitch: 153 → 198 K.
- **But the framework's own nuclei limit T₂** (Kanai law, COF-5 cell):

  | COF-5 version | bath T₂ | limited by |
  |---|---|---|
  | as made | 22.5 µs | ¹H |
  | deuterated | 148 µs | ¹¹B |
  | deuterated, boron-free | 212 µs | ²H |

  With these baths, only the 50 nm, 2 nm-pitch wire closes at room temperature (5.5–7.5 %). A 100 nm wire stays above 10 % at any temperature unless the hydrogen density drops ~10×.
- **Rule carried over from the materials screen.** Boron and nitrogen have no spin-0 isotope, so boronate frameworks can never be made nuclear-spin-free. Use carbon/oxygen (and deuterium) frameworks.

**Fixes and costs.**
- **Fixes:** limits 1 and 5, for short wires.
- **Costs:**
  - chemistry R&D;
  - mounting the framework on diamond;
  - one radical per site;
  - single-spin readout still goes through the NV.

**First test** [Reversible]. Pulsed ESR (T₁, and phase memory time with decoupling) on a deuterated, boron-free radical COF at 77–295 K. The target is a phase memory time ≥ 0.2 ms at 295 K.

**IP flag.** This sweep found no prior art for "a COF radical lattice as a spin bus between NV cells". Run a proper prior-art search before any disclosure.

### D. SiC platform (rank 4, plan B)

**Host properties.**
- SiC is softer than diamond: θ_D 1,150 K against 2,218 K [N, Materials Project]. Expect lower temperature margins.
- Its natural-abundance bath, 1.14 ms [N], matches the measured divacancy Hahn echo:
  - > 1 ms [M, Christle et al., [Nat. Mater. 2015](https://www.nature.com/articles/nmat4144)];
  - 1.3 ms [M, Seo et al. 2016].

  This agreement checks the screen's bath model.

**Evidence.**
- Room-temperature entangled register on SiC-on-insulator (SiCOI): divacancy + ¹³C, F = 0.89 [M, [arXiv:2311.06541](https://arxiv.org/abs/2311.06541)].
- Room-temperature electrical (photoelectric) readout of the divacancy PL3 and of PL5–PL7, with PL5 and PL7 the strongest [M, [arXiv:2512.05283](https://arxiv.org/abs/2512.05283)].
- Electrical readout of ~540 silicon vacancies in SiCOI, T₂ ≈ 7 µs [M, [arXiv:2511.22485](https://arxiv.org/abs/2511.22485)].
- Strain raises readout contrast above 60 % [M, [arXiv:2506.00345](https://arxiv.org/abs/2506.00345)].
- Chlorine defects:
  - telecom zero-phonon lines with Debye–Waller factors up to 39 % [M, [arXiv:2605.03717](https://arxiv.org/abs/2605.03717)];
  - up to ~59 % for Cl1 at 1539 nm, with room-temperature magnetic resonance [M, [doi:10.1063/5.0351442](https://doi.org/10.1063/5.0351442), found via Zenodo].
- Single Er³⁺ ions emitting in the C-band at room temperature in SiCOI microrings, Purcell-enhanced [M, [arXiv:2605.05815](https://arxiv.org/abs/2605.05815)]. This is a photon source; the abstract frames Er spin operation as cryogenic.

**Fixes and costs.**
- **Fixes:** limit 4 in part (one chip can be a 150–200 mm wafer [A, industry]), limit 3 (electrical readout), and manufacturability in CMOS foundries.
- **Costs:** weaker spins at high temperature. No #19-style temperature ladder has been run for SiC yet.

**First test** [Reversible]. Desk work: run the #19 cell ladder for a divacancy or PL6 cell, using measured SiC T₁(T).

### E. Warm photonic interconnect: narrowband hBN spin emitters (rank 5, long shot)

**Why the link must be optical** [N].
- At 5 GHz the thermal occupation is ~320 photons at 77 K and ~1,200 at 295 K.
- At 637–1550 nm it is < 10⁻¹³ even at 295 K.
- A warm chip-to-chip quantum link must therefore be optical. The bottleneck is making indistinguishable photons at that temperature.

**Evidence.**
- One hBN emitter type has sub-100 MHz excitation linewidths from 3 to 300 K. Spectral diffusion remains [M, Dietrich et al., PRB 101, 081401 (2020), [arXiv:1903.02931](https://arxiv.org/abs/1903.02931)].
- Thermal processing makes dense narrowband emitters; > 25 % show optical spin readout at room temperature [M, [arXiv:2501.15341](https://arxiv.org/abs/2501.15341)].

**Limit.** Boron and nitrogen have no spin-0 isotopes, so hBN's nuclear bath cannot be purified (Kanai, natural BN: 5.6 µs [N]). hBN can serve as an interface qubit, not a memory.

**First test** [Reversible]. Through a partner: two-photon (HOM) interference between two hBN spin emitters at 77 K, and spin T₂ at 77 K.

### F. Watch list (no action now)

- **Levitated nanodiamond arrays:** torsional coupling > 119 kHz (proposal) [[arXiv:2504.08194](https://arxiv.org/abs/2504.08194)].
- **Triplet spins at nanotube quantum defects:** room-temperature near-infrared optical readout; transient triplets, aimed at sensing [[arXiv:2610.29447](https://arxiv.org/abs/2610.29447)].
- **Triangulene diradicals:** computed T₂ 0.21 ms at 10 K when deuterated [[arXiv:2607.08634](https://arxiv.org/abs/2607.08634)].
- **H@POSS:** an endohedral alternative to N@C₆₀ with T₂ 280 ± 76 µs at 90 K; no room-temperature data [[arXiv:2309.09365](https://arxiv.org/abs/2309.09365)].
- **N@C₆₀ inside suspended nanotubes:** theory [[arXiv:2605.15521](https://arxiv.org/abs/2605.15521)]. Nanotube "peapods" would give the carbon-only host that section 4 requires.
- **Defect–phonon engineering:**
  - heterophase SiC interfaces that reshape defect–phonon coupling [[arXiv:2609.33545](https://arxiv.org/abs/2609.33545)];
  - boron vacancies 10–100× brighter in rhombohedral BN (theory) [[doi:10.1038/s42005-026-02862-7](https://doi.org/10.1038/s42005-026-02862-7)].
- **Hybrid decoupling + rf nuclear control:** better cell gates, which bears on k [[arXiv:2608.20742](https://arxiv.org/abs/2608.20742)].
- **Error correction on sparse random graphs:** relevant if NV placement stays random [[arXiv:2610.12597](https://arxiv.org/abs/2610.12597)].

## 3. What room temperature would take: both halves

**Wire spec at 295 K** [N]. Same link model as #19: three controlled operations per hop, T₂ = min(bath, ⅔ T₁).

| wire | link time | T₁ needed, 10 % error | T₁ needed, 5 % (2× margin) | N@C₆₀ (174 µs): error | COF lower bound (307 µs), clean bath: error |
|---|---|---|---|---|---|
| 50 nm, 2 nm pitch | 11.5 µs | 164 µs | 337 µs | 9.5 % | 5.5 % |
| 100 nm, 2 nm pitch | 23.1 µs | 328 µs | 674 µs | 18 % | 10.7 % |
| 50 nm, 3 nm pitch | 25.9 µs | 369 µs | 759 µs | 20 % | 11.9 % |
| 100 nm, 3 nm pitch | 51.9 µs | 739 µs | 1.5 ms | 36 % | 22 % |

The bath must also be at least as long as T₂ = ⅔ T₁.

**NV cells** [N]. #19 cell model with optimal-control gates (k = 2); threshold 0.82 %.

| readout (photons per shot) | max T at 1 T | max T at 3 T |
|---|---|---|
| 0.3 (today's best optics) | 160 K | 202 K |
| 3 (10×) | 205 K | 268 K |
| 30 (100×) | 272 K | ≥ 350 K (0.48 % at 295 K) |

**Reading.**
- Even a perfect wire leaves the machine at the cells' cap.
- Room temperature needs both a better wire and ~100× brighter readout at 3 T.
- Electrode readout counts as that lever only if its signal-to-noise per shot beats optics by ~100×. Nobody has shown that.

## 4. Correction to the baseline: the wire's host matrix

**The check.** #19 assumed a 2 ms nuclear bath for a "deuterated matrix" [A]. The Kanai law gives:

| host | bath T₂ | note |
|---|---|---|
| solid C₆₀ (proton-free, natural ¹³C) | 2.07 ms | matches the assumption |
| toluene-d8 glass | ~42 µs | outside the law's fitted range, indicative only |
| deuterated COF | 0.15–0.21 ms | |

**N@C₆₀ link error at 77 K** (the go-plan design point) [N]:

| host | 50/2 nm | 100/2 nm | 50/3 nm | 100/3 nm |
|---|---|---|---|---|
| C₆₀ host | 0.6 % | 1.1 % | 1.2 % | 2.5 % |
| deuterated boron-free COF | 5.3 % | 10.3 % | 11.5 % | 22 % |
| toluene-d8 glass | 24 % | 42 % | 46 % | 71 % |

**What changes.**
- The requirement is "N@C₆₀ chains in a carbon-only host" (solid C₆₀, nanotube peapods), not "deuterated".
- The go-plan's 77 K link margin (1.3–2.6 % against 10 %) holds only with such a host.

**Confidence: Medium.**
- The law is extrapolated for dense organics.
- The C₆₀ cage keeps matrix nuclei a few ångström from the spin, which may help.

**Test.** Literature first: measured N@C₆₀ T₂ in solid C₆₀ against a deuterated solvent, near 77 K.

## 5. Materials Project screen

**Query.**
- Band gap ≥ 2.0 eV (PBE), energy above hull ≤ 0.12 eV/atom, non-magnetic, ≤ 3 elements.
- Light, closed-shell elements only.
- θ_D from the Voigt–Reuss–Hill elastic moduli (Anderson 1963).
- "Purifiable" means every element has a stable spin-0 isotope (even Z, not Be).
- Kanai bath T₂ at natural abundance is given where the isotope table covers all elements.

| host (purifiable) | θ_D | PBE gap | bath T₂ (natural) |
|---|---|---|---|
| diamond (C) | 2,218 K | 4.4 eV | 0.98 ms |
| SiC | 1,150 K | 2.2 eV | 1.14 ms |
| Mg₂SiO₄ (spinel) | 898 K | 4.8 eV | – |
| MgO | 896 K | 4.4 eV | – |
| CaO₂ | 854 K | 2.8 eV | – |
| MgSiO₃ | 844 K | 5.8 eV | – |
| SiO₂ | 688 K | 5.4 eV | 2.9 ms |

**Stiff but not purifiable:**

| host | θ_D | bath T₂ (natural) |
|---|---|---|
| Al₂O₃ | 2,014 K | – |
| BN | 1,894 K | 5.6 µs |
| BeCN₂ | 1,677 K | – |
| B₄C | 1,449 K | 4.2 µs |
| Be₃N₂ | 1,433 K | – |

**Conclusion.**
- No hidden host material exists.
- The next tier (MgO, silicates) is ~2.5× softer than diamond.
- Every stiffer alternative contains B, N, Al or Be and cannot be made nuclear-spin-free.
- High-temperature spin qubits therefore belong in diamond, then SiC.

**Caveats.** The screen is a descriptor heuristic, not evidence about any defect. PBE underestimates band gaps.

## 6. Literature sweep: coverage and bias

- **arXiv:** 159 records from 11 topic queries (25 newest each). This is where the signal was.
- **Zenodo:** 80 records, of which about 4 were relevant:
  - the Cl-in-SiC journal paper;
  - rhombohedral BN;
  - an NV formation-yield dataset;
  - the sparse-graph QEC preprint.

  The rest is unrelated or not peer-reviewed. Zenodo is not a useful search source for this field.
- **Bias.** Newest-first queries miss foundational papers. Yao 2012, Dolde 2013, Bar-Gill 2013, Dietrich 2020 and Christle 2015 were added by hand and checked against their sources. The most important prior-art paper (Yao 2012) would have been missed otherwise.

## 7. DARPA QBI and the e-mail

**DARPA QBI** ([darpa.mil, 7 Oct 2026](https://www.darpa.mil/news/2026/four-more-teams-enter-quantum-benchmarking-initiative-final-stage)).
- Atom Computing, Diraq, IBM and IonQ entered Stage C. Microsoft and PsiQuantum were already there through US2QC. DARPA expects more promotions.
- The programme asks whether any approach reaches utility scale (value exceeds cost) by 2033.

What it means for us:
1. Use it as an evaluation lens. Our 77 K niche (helium-free fault-tolerant memory and network node) is not utility-scale computing.
2. No open entry point for new teams was found.
3. Whether a Czech/Slovak company is eligible is uncertain; check before spending effort. EU instruments are the closer match [A].

**The e-mail.**
- It is Daylight Solutions marketing for the Stretto tunable narrow-linewidth laser (369–1800 nm), mentioning a QBI event. It is not a DARPA message.
- The 77 K design uses non-resonant green excitation and does not need it.
- It becomes relevant only for a later resonant testbed: ≤ 10 K NV readout at 637 nm, SiC divacancies near 1.1 µm, Er or Cl defects near 1.5 µm, hBN excitation spectroscopy.
- Verify the sender before opening links or attachments, and share nothing about the stealth work.
- No action.

## 8. Second opinion

| dimension | confidence | reason |
|---|---|---|
| technical rigour | Medium | Models reproduced exactly and every number tagged. But most 2025–26 evidence is abstract-level and from single groups, the COF temperature law is assumed, and the Kanai law is extrapolated for organic hosts. |
| business viability | Medium | The alternatives keep the same NV core and add cheap tests, and there is a Czech partner for electrode readout. Prior art limits IP. |
| risk / blind spots | Medium (Low in the first draft) | Revised: electrode readout was first treated as solving addressing; it is a stated goal, not a result. Added the 77 K and speed caveats, the host-matrix correction and the Yao 2012 prior art. |

**The three biggest challenges.**
1. **"Wire-less" moves the hard problem to placement:** NV pairs 10–25 nm apart with high yield. Without that, alternative A collapses.
2. **Several rows rest on a single abstract** (COF radicals, narrow hBN lines). Treat them as leads, not facts.
3. **Prior art.** Spin-chain-linked NV registers (2012) and electrode-read dense arrays (stated goal) are published. The moat must be the engineering: 77 K operation, network code, nuclear-memory cells and readout integration.

## 9. Decisions, lean path, fundraising

**Decisions.**
1. Keep the 77 K NV-cell design as the baseline. [Reversible]
2. Open a parallel "wire-less" branch: electrode readout and dense NV cells. The first step is a conversation with the Nesládek group under NDA. [Reversible]
3. Change the wire requirement in the go-plan to "carbon-only host". [Reversible]
4. Cite Yao et al. 2012 in all architecture and IP material. [Hard to Reverse if left out of a patent filing]
5. Keep SiC as plan B, with a desk ladder run only. [Reversible]
6. QBI: monitor, no application. Stretto: no action. [Reversible]

**Lean path (about two weeks, near-zero cost).**
1. The Nesládek conversation: electrode readout at 77 K, minimum pitch, readout time.
2. A literature check of P1 T₂ at 77 K and of N@C₆₀ T₂ in solid C₆₀.

**Ideal path.** Add:
- ESR of a deuterated, boron-free radical COF at a university ESR lab;
- the SiC cell ladder;
- hBN two-photon interference at 77 K through a partner.

**Fundraising lens.**
- **Strengthens the story:** "read out on a chip with electrodes" is a semiconductor story investors understand, and "no exotic wires" removes a chemistry risk from the pitch.
- **Complicates it:** the core idea is published, so differentiation must be the engineering.
- **So what:** if electrodes can resolve NVs ~20 nm apart at 77 K, the #1 scale risk of go-plan §13 (readout pitch against wire length) disappears. That is the largest value lever this round found.

## 10. If we go with electrodes: will we have something useful? (added 2026-10-25)

**Short answer.** Yes, if two things that have not been shown both work:
1. reading NVs about 20 nm apart one by one;
2. doing so at 77 K.

**Then we get the simplest version of the machine:**
- all diamond, no molecular wires, liquid nitrogen, error-corrected;
- up to a few hundred logical qubits per chip;
- 0.1–1 ms rounds.

It is useful for a niche: fault-tolerant memory, error-corrected sensing, and simulation of spin models. It is not useful for cryptography or large chemistry.

If 20 nm addressing fails, electrodes still give two things:
- compact sensor chips, a possible revenue path;
- simpler readout for the wired design.

**Outcome ladder.**

| what electrodes deliver | what we can build | what it is good for |
|---|---|---|
| readout at 77 K, with the laser still picking the NV (today's demos, but cold) | the wired design with chip-scale readout; wires still needed | as in go-plan §13: ~10–50 logical qubits; sensor chips |
| + individual NVs read ~20 nm apart | the wire-less dense NV processor | fault-tolerant memory, error-corrected sensing, spin-model simulation with ~100+ logical qubits (hours to days per run) |
| + per-shot signal 10–100× better than optics | rounds ~0.06–0.6 ms; cells up to ~270 K at 3 T (section 3) | the same uses, faster and warmer |

**Why wire-less beats the wired design** (estimates [N]):
- **Fewer parts.** Diamond, metal electrodes, microwaves and one laser. No N@C₆₀ supply chain, no carbon-only host, no chain ordering.
- **More error margin.**
  - Today the ~10 % links set the margin: d ≈ 21–25, i.e. ~900–1,250 cells per logical qubit (go-plan §13).
  - Direct gates at 77 K are decoherence-limited at 3×10⁻⁵–5×10⁻⁴.
  - If control errors reach 10⁻⁴–10⁻³ against a ~1 % threshold, d ≈ 7–15, i.e. ~100–450 cells per logical qubit (2–10× fewer). Control, not coherence, will set this.
- **Readout pitch stops being the #1 scale risk.**

**What it still will not do:**
- **Speed:** rounds stay at ~0.1–1 ms unless electrode readout beats optics. Today it is slower, because of photocurrent delays.
- **Scale-out:** the machine is one chip. A network node would still need a photonic interface at ≤ 10 K.
- **Room temperature:** the cells cap at ~160–270 K.
- **Large applications:** no cryptography, no FeMoco-scale chemistry.

**The catch: what electrodes do not do yet.**
- In the single-NV demonstrations found, the laser focus still selects the NV and the electrodes only collect the current.
- Reading NVs 20 nm apart needs one more ingredient. Either:
  - gate electrodes that switch neighbouring NVs dark. Switching single NVs' charge state with gate electrodes has been shown (Grotz et al., Nat. Commun. 3, 729 (2012); Hauf et al., Nano Lett. 14, 2359 (2014); Schreyvogel et al. 2015), but not at tens-of-nm pitch;
  - or frequency addressing in a field gradient with a shared photocurrent. Its background noise grows with the number of NVs in the laser spot.
- Placement becomes the critical path: NV pairs ~20 nm apart with good yield.

**Milestones that would prove usefulness** (each one a funding story):
1. Two NVs ~20 nm apart, read separately by electrodes at 77 K.
2. A direct NV–NV gate at 77 K, with error first ≤ 10⁻² and then ≤ 10⁻³.
3. A small logical memory below threshold at 77 K (distance 3, about 17 cells). Diamond fault-tolerant logical-qubit demonstrations known to me ran at cryogenic temperature, so this would probably be a first; verify before claiming it.

**Confidence.**
- Medium-Low that the wire-less path works: three steps have not been shown.
- High that, if it works, it beats the wired design on simplicity and overhead.

[Reversible]

## 11. If the moat holds: is it a general fault-tolerant quantum computer? (added 2026-10-25)

Assumes all seven experiments of the crypto rethink (§10) pass and the dense wire-less design
works. Numbers from this session's models [N]; competitor figures [recalled, roadmaps].

**Verdict: yes, a real general-purpose FTQC, with a specific profile: many logical qubits, slow
clock, cheap, deployable.** Think "a GPU with enormous memory and a low clock": it wins where qubit
count or cost is the bottleneck, loses where sequential depth is.

| what makes an FTQC useful | ours (engineering maximum) | superconducting (IBM/Google) | ions / atoms |
|---|---|---|---|
| logical qubits per machine | 10⁴–10⁵ on < 1 mm² of diamond (450 cells each); bounded by control electronics, not physics | 10²–10³ planned 2029–2031 (IBM Starling ~200) | 10²–10³ planned |
| logical error | 10⁻¹² per layer at p = 3×10⁻⁴, d = 15 | similar at d ≈ 25–27 | similar |
| logical clock (one layer) | 1.3–30 ms (rounds 60 µs–1 ms) → **30–800 layers/s** | 20–50 µs → 20–50 k layers/s | ~ms → 100–1,000 layers/s |
| universal gates | magic-state factories, standard; cells to spare → many factories | standard | standard |
| connectivity | 2D nearest-neighbour; lattice surgery costs d rounds | 2D nearest-neighbour | all-to-all / reconfigurable (better) |
| scale-out | one chip, no warm interconnect; but one chip holds 10⁴–10⁵ logical qubits | modular links in development | photonic links in development |
| cost, power, footprint | rack, watts, liquid nitrogen; EUR 30–100 M programme | cryo halls, 5–26 kW per refrigerator + ³He; USD billions | UHV/laser systems; hundreds of millions |

**Where qubit abundance turns into speed, and where it does not.** Our clock is 50–1,000× slower
than superconductors and in the ion/atom class. Two kinds of workload let qubits buy back time:
- **Independent runs** (factoring with Ekerå–Håstad/Regev tradeoffs; batch sampling; many
  instances of the same circuit): s regions on one chip, no links, wall-clock ÷ s.
- **Shot-noise-limited estimation** (phase estimation split into N shorter independent runs):
  precision ∝ 1/(T√N), so depth per run falls by √N. 10³ parallel copies of a 2,200-logical-qubit
  chemistry instance need ~10⁹ cells (≈0.4 mm² at 20 nm pitch, ~400 W of flood light, ~6 TB/s of
  readout [N, rough]) and cut the depth ~30×.

Depth-bound algorithms that cannot be split (a single long phase-estimation chain at the
Heisenberg limit, deep sequential oracles) stay slow: FeMoCo-class chemistry is ~10⁷–10⁸ walk
steps × ~10² layers → 23–230 days at 60 µs rounds, 1–7 days only with the √N trick [N, rough].

| workload | useful? | why |
|---|---|---|
| large quantum simulation of spin/lattice models (10²–10³ logical qubits, 10⁶–10⁸ T gates) | **yes**: hours to days | depth moderate, qubits abundant |
| chemistry, moderate active spaces (50–100 orbitals) | **yes**: days | λ/ε ~ 10⁶ |
| frontier chemistry (FeMoCo-class) | marginal: weeks to months, days with √N parallelism | depth-bound phase estimation |
| error-corrected storage inside the machine; many-qubit algorithms with shallow depth (QRAM-like lookups, wide circuits) | **yes, uniquely** | 10⁴–10⁵ logical qubits is what no one else offers |
| cryptanalysis (government programmes only) | days per key with tradeoffs (§ crypto rethink) | independent runs |
| optimisation / ML with quadratic speedups | **no**, on any hardware (Hoefler et al. 2023); worse for us | slow clock |
| network node, distributed QC | **no at 77 K** | no coherent photonic interface above ~10 K |
| on-premise, defence, edge, teaching | **yes, uniquely** | rack, nitrogen, watts |

**Against the 2029–2031 field.** Competitors will have demonstrated 10²–10³ logical qubits before
our first d = 3 memory (month 15–18 of the compressed plan); our 10³–10⁴-logical-qubit machine
arrives ~2031–2033. By then the edge is not being first; it is logical qubits per euro and per
watt, and being installable in an ordinary data centre. The moat is engineering (77 K operation,
nanoscale electrode readout, nuclear-memory cells, network code), not the concept (Yao 2012).

**Second opinion.** Technical rigour Medium (all numbers from first-order models in this session;
the √N parallel-estimation figure and the FeMoCo depth are rough). Business viability Medium
(the profile matches what HPC centres and governments buy: a machine in the data centre). Risk
Medium-Low→Medium: the verdict is conditional on seven unproven experiments (probability Low),
and on control electronics scaling to 10⁷ cells. Confidence that a working version would be a
useful general FTQC: **Medium-High**; that the version gets built: Low.

## 12. Can FeMoCo run in parallel, and how? (added 2026-10-25)

**Why it is hard.** Ground-state energy by phase estimation is one sequential chain: ⌈πλ/2ε⌉ walk
steps (Lee et al. 2021, Eq. 23), each a block encoding of ~11,000–17,000 Toffolis. For the two
FeMoCo models: Reiher (2,142 logical qubits, 5.3×10⁹ Toffolis) and Li (2,196, 3.2×10¹⁰) [M, Lee et
al., PRX Quantum 2, 030305]; λ ≈ 306 and ≈ 1,201 Ha [recalled; verify], ε = 1 mHa → 4.8×10⁵ and
1.9×10⁶ steps [N]. One chain cannot be split across machines (no fast-forwarding; Heisenberg limit).
On our clock (60 µs–1 ms rounds, 2d rounds per layer) that is 110–1,840 days for Reiher and
2–30 years for Li [N]: the "no" of go-plan §13.

**Four ways to spend qubits for time, all standard, none used in §11.**

| lever | what it does | gain | cost | source |
|---|---|---|---|---|
| A. time-optimal lattice surgery | every logical layer takes one measurement/reaction time instead of 2d rounds; for us the reaction time is the readout round, since decoding is fast at these speeds | ≈ 2d ≈ **30×** | ~d× more cells (Litinski: naively 2n·n_L qubits) | Fowler 2012, [arXiv:1210.4626](https://arxiv.org/abs/1210.4626); Litinski 2019, [arXiv:1808.02892](https://arxiv.org/abs/1808.02892) |
| B. ancilla-heavy block encodings (QROAM) | parallel table lookups cut the Toffoli depth of each walk step | **3–10×** | ~10× ancilla per copy | Low, Kliuchnikov & Schaeffer 2018; Berry et al. 2019 [recalled] |
| C. gap-limited depth, precision from samples | each run resolves only to the spectral gap Δ (depth O(Δ⁻¹ polylog(Δ/ε)) instead of O(ε⁻¹)); the ε precision comes from many short **independent** runs, which our chip runs in parallel regions with no quantum links | **Δ/ε** in depth | (Δ/ε)²/γ² copies (γ² = initial-state overlap) | Wang et al. 2023, [arXiv:2209.06811](https://arxiv.org/abs/2209.06811) (depth cut 43–78× on their test molecules); Lin & Tong 2022; Ding & Lin 2023 [recalled] |
| D. entangled parallel phase estimation | N entangled copies reach precision 1/(N·T): depth ÷ N at the Heisenberg limit (parallel and sequential uses of the unitary are interchangeable, van Dam et al., PRL 98, 090501 (2007)) | up to N | works only on copies already projected onto the ground state (eigenstate filtering, Lin & Tong 2020, depth ~1/Δ); otherwise success ∝ γ^{2N} | research-grade; not in the numbers below |
| E. fragmentation / embedding | split the cofactor into active spaces solved in parallel, classical glue | large | approximate chemistry | standard practice |

**Numbers** (Reiher model; Li in brackets; d = 15) [N, `crypto_rethink` scratch run]:

| stack | 60 µs rounds | 1 ms rounds |
|---|---|---|
| standard surgery, sequential steps | 110 d [667 d] | 1,840 d [30 y] |
| + A time-optimal (×15 cells) | 3.7 d [22 d] | 61 d [370 d] |
| + B depth ÷3 | 1.2 d [7.4 d] | 20 d [123 d] |
| + B depth ÷10 | 0.4 d [2.2 d] | 6 d [37 d] |
| + C, Δ = 5 mHa, γ² = 0.5 → ÷5 with 50 copies | **~2 h [~11 h]** | **~1.2 d [~7 d]** |

Cells for the last row: 50 copies × 2,142 logical × 450 cells × 15 (time-optimal) ≈ 7×10⁸ →
0.29 mm² at 20 nm pitch, ~290 W of flood light, ~6.5 L/h of nitrogen, ~1.5 TB/s of readout [N].
Lee et al.'s superconducting estimate: < 4 days with ~4 million physical qubits at 1 µs cycles.

**So: yes, FeMoCo-class chemistry runs in days, and in hours in the good case, on a chip of
~10⁹ cells.** Not by splitting one phase-estimation chain across machines, but by (A) making each
logical step as fast as one readout, (B) widening each step with ancilla, and (C) running many
short, independent estimations side by side and combining them statistically. The early-fault-
tolerant algorithms of lever C were written for depth-limited machines; a chip with unlimited width
is exactly where they pay.

**What physics still limits it.**
- **The gap Δ.** Lever C gives nothing if FeMoCo's effective gap (to excited states that overlap
  the initial state) is below ε. FeMoCo's low-lying spectrum is dense; Δ is unknown. With Δ ≤ 1 mHa
  the table stops at the "+B" rows: 0.4–6 days [2–37 days].
- **The overlap γ².** Every copy that projects onto an excited state is wasted; overlaps are
  believed to shrink with system size (Lee et al. 2023, Nat. Commun., on the evidence for
  exponential advantage) [recalled].
- **Laser and control budget.** ~1 kW of flood light (≈ 1 mm² at 20 nm pitch, 2.5×10⁹ cells) is a
  practical ceiling; lever D or more copies would exceed it.
- Everything is conditional on the dense wire-less chip (the seven experiments of the crypto
  rethink §10).

**Corrections to earlier sections.** §11 called frontier chemistry "marginal"; with levers A–C it
is "days, hours in the good case". The 2d-rounds-per-layer assumption in the crypto rethink §2 and
in §11 above was conservative: lever A alone speeds every runtime there by ~30× at ~15× cells
(RSA-2048 per run: ~1 day → ~1 hour at 60 µs rounds; 18 days → ~0.6 days at 1 ms).

Confidence: Medium that the levers compose as stated (A and B are textbook; C's gain depends on an
unknown Δ); the λ values and the ~d× overhead of lever A are recalled and must be verified.

### 12a. Verification of the recalled numbers (added 2026-10-25, primary sources read)

| claim | verdict | what the source says |
|---|---|---|
| λ_THC = 306 Ha (Reiher), 1,201 Ha (Li) | **confirmed**: 306.3 and 1,201.5 Ha | Lee et al. 2021, Tables 4–5 (THC ranks 350 and 450; ε_PEA ≤ 1 mHa, ε_THC ≤ 0.6 mHa, total 1.6 mHa). The paper itself states "483,000 inner loops" for Reiher; its text gives 483,000 × 13,880 ≈ 6.7×10⁹ Toffolis against 5.3×10⁹ in the table (internal inconsistency; both appear) |
| time-optimal layer time independent of d | **confirmed** | Fowler 2012: execution time = (number of T layers) × (physical measurement time), "independent of the error correction strength"; canonical T gate 45d/4 rounds vs one measurement |
| time-optimal qubit overhead ≈ d× | **confirmed by derivation, not stated as such** | Fowler: "worst-case 40 % space-time volume increase", ~15 % for large problems. Volume ≈ qubits × time, and time falls by ~d, so qubits rise by ~d × (1.15–1.4). Litinski 2019 §5: units of 2n qubits are pipelined, n_u = t_u/t_m + 1, with unit preparation ~113 🕒 (= 113 d cycles); for t_m = 1 µs that is 1,470–3,052 units of 2.2–15×10⁵ qubits. For us t_m = one readout round, so n_u ≈ d × (layer prep in 🕒): the overhead is ~d, not the thousands of the superconducting case |
| baseline "2d rounds per layer" | **conservative by ~2×** | Litinski's fast block consumes one magic state per 🕒 = d cycles; so lever A's gain is ≈ d (15×), not 2d, against a fair parallel-layer baseline, at ≈ d × (1.15–1.4) cells |
| lever C: depth O(Δ⁻¹), samples ∝ (Δ/ε)²/η | **confirmed** | Wang et al. 2023, Theorem 1.1: T_max = O(Δ⁻¹ polylog(ε⁻¹η⁻¹Δ)), T_tot = O(η⁻² ε⁻² Δ polylog); runs ≈ T_tot/T_max ≈ η⁻²(Δ/ε)². Corollary 1.2 trades depth for runs with α ∈ [0,1]. Assumes a **known lower bound Δ on E₁ − E₀** and that excited states "do not interfere too much". Their examples have gaps of 264 and 468 mHa (ethylene carbonate, PF₆⁻), 43× and 78× gate-count cuts |
| FeMoCo initial-state overlap | **better than assumed**: η ≈ 0.9 | Berry et al., PRX Quantum 6, 020327 (2025): MPS bond dimension 4,000 gives overlap² ≈ 0.9 with a *candidate* ground state; whole procedure (preparation + filtering + QPE) 7.3×10¹⁰ Toffolis, "excluding the search over candidate states". A single determinant has overlap ~10⁻⁷ (Lee et al. 2023, secondhand) |
| FeMoCo gap Δ | **unknown**, the open point | Berry et al. note low-bond-dimension MPS candidates for different low-energy states without a reliable energy ordering (secondhand): the low-lying spectrum is dense and the ground state is not certified. No source gives a Δ lower bound for FeMoCo |

**Does "C holds" make it doable?** Yes. With η = 0.9 and Δ = 5 mHa the run count is η⁻²(Δ/ε)² ≈ 31
copies (not 50): ~4.5×10⁸ cells with lever A → 0.18 mm² at 20 nm, ~180 W of light, ~0.5 TB/s
readout, and a decoder farm of ~10⁶ patches (≈1,500–17,000 decoder cores at 1 ms–60 µs rounds [A]).
Runtimes: Reiher ~2 h (60 µs rounds) to ~1.2 d (1 ms); Li ~11 h to ~7 d; with Berry et al.'s
complete procedure (7.3×10¹⁰ Toffolis, ≈2× the Li count) about 1 day to 2 weeks. If Δ turns out
≤ 1 mHa, C gives nothing and A + B leave 0.4–6 d (Reiher) and 2–37 d (Li): still doable, slower.

**What "C holds" requires that nobody has shown for FeMoCo:** a certified lower bound on the gap
between the ground state and the lowest excited state carrying weight in the MPS initial state,
in the right symmetry sector. That is a classical computation (DMRG excited states) worth
commissioning before any hardware claim about FeMoCo in hours.

## Sources

**Preprints** (arXiv): [2603.16502](https://arxiv.org/abs/2603.16502), [2607.15869](https://arxiv.org/abs/2607.15869), [2510.25619](https://arxiv.org/abs/2510.25619), [2512.05283](https://arxiv.org/abs/2512.05283), [2511.22485](https://arxiv.org/abs/2511.22485), [2511.08874](https://arxiv.org/abs/2511.08874), [2311.06541](https://arxiv.org/abs/2311.06541), [2605.05815](https://arxiv.org/abs/2605.05815), [2605.03717](https://arxiv.org/abs/2605.03717), [2609.33545](https://arxiv.org/abs/2609.33545), [2506.00345](https://arxiv.org/abs/2506.00345), [2506.03529](https://arxiv.org/abs/2506.03529), [2309.09365](https://arxiv.org/abs/2309.09365), [2610.29447](https://arxiv.org/abs/2610.29447), [2605.15521](https://arxiv.org/abs/2605.15521), [2607.08634](https://arxiv.org/abs/2607.08634), [2504.08194](https://arxiv.org/abs/2504.08194), [2608.20742](https://arxiv.org/abs/2608.20742), [2501.15341](https://arxiv.org/abs/2501.15341), [2610.12597](https://arxiv.org/abs/2610.12597).

**Foundational papers:**
- Yao et al., [Nat. Commun. 3, 800 (2012)](https://doi.org/10.1038/ncomms1788)
- Dolde et al., Nat. Phys. 9, 139 (2013), [arXiv:1212.2804](https://arxiv.org/abs/1212.2804)
- Bar-Gill et al., [Nat. Commun. 4, 1743 (2013)](https://doi.org/10.1038/ncomms2771)
- Christle et al., [Nat. Mater. (2015)](https://www.nature.com/articles/nmat4144)
- Dietrich et al., PRB 101, 081401 (2020), [arXiv:1903.02931](https://arxiv.org/abs/1903.02931)
- Siyushev et al., Science (2019)
- Kanai et al., PNAS 119, e2121808119 (2022)
- Nickerson, Li & Benjamin, Nat. Commun. 4, 1756 (2013)

**Zenodo-found records:**
- [10.1063/5.0351442](https://doi.org/10.1063/5.0351442)
- [10.1038/s42005-026-02862-7](https://doi.org/10.1038/s42005-026-02862-7)
- [10.5281/zenodo.23328215](https://doi.org/10.5281/zenodo.23328215)
- [10.5281/zenodo.23184962](https://doi.org/10.5281/zenodo.23184962)

**Other sources:**
- Materials Project API: [materialsproject.org](https://next-gen.materialsproject.org/)
- DARPA QBI: [darpa.mil](https://www.darpa.mil/news/2026/four-more-teams-enter-quantum-benchmarking-initiative-final-stage)
- Nesládek group: [2026 talk](https://www.lasphys.com/workshops/book-of-abstracts/2026/talks/4097.html), [CTU thesis](https://www.fbmi.cvut.cz/sites/default/files/2024-07/SOUCEK_disertationV04final.pdf)

## Files

All files are in `outputs/2026-10-25_alternatives-discovery/`.

| file | what it is |
|---|---|
| `wire_and_coupling_scan.py` and `.json` / `.log` | wire spec, wire candidates, COF and matrix baths, direct NV–NV gates, dark-spin chains, NV cells against readout brightness, thermal photons; checked against the #19 link model |
| `mp_host_screen.py` and `.json` | Materials Project screen; the API key is read from `MP_API_KEY` by the repository client and never printed |
| `lit_sweep.py` and `.json` | arXiv and Zenodo sweep |

To re-run the scan, start from `QChipAlpha-verify`:
`PYTHONPATH=src ../QChipAlpha/.venv/bin/python ../outputs/2026-10-25_alternatives-discovery/wire_and_coupling_scan.py out.json`
