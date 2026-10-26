# Pitch, roadmap and use cases for the 77 K diamond fault-tolerant platform

Date: 2026-10-25
Inputs: today's analyses (`2026-10-25_alternatives-discovery.md` §10–12a, `2026-10-25_crypto-scale-rethink.md`
§10–11, `2026-10-25_payback-analysis.md`) and a judge panel: three independent drafts (sovereign-first,
data-centre accelerator, diamond platform ladder) scored by three judges (deep-tech investor, European
programme officer, skeptical NV/QEC physicist). Panel data: scratchpad `panel.json`.
Tags: [M] measured/published; [N] computed in our models; [A] assumption; (derived) = arithmetic on brief numbers.

## Three-line summary

1. **Pitch:** a fault-tolerant quantum partition for a national HPC centre, in a rack, on liquid nitrogen:
   slow per logical layer, wide in logical qubits, cheap per logical qubit, installable anywhere. Buyer and
   product logic from the data-centre draft; honesty and funding discipline from the sovereign draft; the
   month-27 milestone arithmetic from the platform draft. Sensing as a first product is dropped (the lean
   case never pays back and produces no data on the deciding experiments).
2. **Headline that survives a checker:** not "10⁴–10⁵ logical qubits" but a stepped claim: month 27,
   10⁵–10⁶ cells = 200–2,200 *stored* logical qubits (IBM Starling / Magne class, two years early);
   month 36, 10⁷ cells = ~22,000 stored / ~1,500 *computing* logical qubits; month 42–48, 10⁸ cells =
   first FeMoCo-class run in days; 10⁵ stored and "FeMoCo in hours" are beyond the 48-month plan.
3. **The first deliverable is a measurement, not a deck:** experiments 1–3 at 77 K with the Nesládek group
   under an IP agreement that puts the results in TSGP, plus the classical DMRG gap calculation. The
   €20–40 M round is sized to Gate 2 (experiments 4–7, first d = 3 memory) and is only fundable on
   measured 1–3, owned IP and a named team.

## 1. Panel result

| draft | physicist | investor | programme officer | kept |
|---|---|---|---|---|
| sovereign and defence-first | 30/40 | 28 | 30 | the honesty: reconciles headline against roadmap; funding route (grants, EDF, national) as co-pilot, not product |
| data-centre accelerator | 28 | 27 | 28 | the buyer (HPC centres, the one class that demonstrably buys: 39–54 deals/yr, median ~USD 10 M; IT4Innovations' IQM at EUR 5 M) and the product logic: width sold as multi-tenancy, a schedulable partition like GPU nodes |
| diamond platform ladder | 24 | 23 | 23 | the month-27 arithmetic and the gating discipline; its own self-diagnosis that sensing generates no data on experiments 4–6 |

Unanimous flaws: every draft let the headline (10⁴–10⁵ logical qubits, "FeMoCo in hours") outrun its own
roadmap (10⁷-cell chip at month 36); two repeated an inconsistent clock claim; none sized magic-state
factories, IP, team or funding instruments.

## 2. Corrections the panel found, accepted and resolved

| issue | resolution |
|---|---|
| **stored vs computing logical qubits** | time-optimal surgery costs ~d× cells, so a chip's computing count is its stored count ÷ d. 10⁷ cells: 22,222 stored, 1,481 computing (d = 15) (derived). Headline uses both numbers. |
| **"50–1,000× slower than superconducting"** | true per QEC round (60 µs–1 ms vs 1 µs). Per logical layer it is 1.2–50× against standard superconducting surgery (25–50 µs) and 6–1,000× against time-optimal superconducting (reaction 1–10 µs) (derived). Quote per round and per layer separately. |
| **magic-state factories never sized** | FeMoCo Reiher with gap trick (÷5) and B = ÷10: 1.7×10⁵ Toffolis/s per copy at 60 µs rounds → 150–300 factories per copy → 7,000–45,000 logical-qubit-equivalents of factories, 3–20× the 2,142 data qubits [N]. The "31 copies in hours" configuration is therefore 2–10×10⁹ cells, 0.8–4 mm², 0.8–4 kW of light: at or beyond the ~1 kW ceiling. Single-copy FeMoCo (0.4–6 d at 60 µs) needs ~6.5×10⁷ cells: a 10⁸-cell chip. **Headline becomes "FeMoCo-class in days on a 10⁸-cell chip"; hours is a stretch beyond month 48.** |
| **T₂ requirement vs pitch** | gate error ≈ t_gate/T₂ with t_gate = 1/J: for 10⁻³ at 10 nm pitch T₂ ≥ 19 ms; at 15 nm ≥ 65 ms; at 20 nm ≥ 154 ms [N]. Experiment 6 is restated: T₂ (with decoupling) ≥ 20 ms at ≤ 10 nm pitch or ≥ 150 ms at 20 nm, for NVs 20–40 nm below electrodes. Deep NVs reach 0.6 s at 77 K [M]; shallow NVs today 10–200 µs [A, literature range]. This is the hardest number in the plan. |
| **readout error vs per-cell error** | experiments 1–2 target ~10⁻² readout error; the 450-cells figure assumed 3×10⁻⁴ for every operation. The surface code tolerates measurement error far above gate error, but cells per logical qubit must be recomputed in AlphaQChip with measurement error 10⁻² (expect ×1.5–2) [open]. |
| **yield vs distance** | 5–10 % dead cells force defect-tolerant layouts; cells per logical qubit rise above 450 by an unquantified factor [open; AlphaQChip run]. |
| **heat and optical budget** | "watts" is the heat at the chip (absorbed fraction of the flood light, mostly in electrodes and defects, to be measured); the laser's electrical draw is 3–10× its optical output; LN₂ removes hundreds of watts at 2–7 L/h. State all three numbers. |
| **flood illumination hits idle cells** | experiment 1 must be run under flood, not confocal, conditions; NV⁻/NV⁰ charge stability under flood and bias at 77 K and 1 T is added to experiment 2. |
| **slow clock as an asset** | real-time decoding and feed-forward within one round is easy at 60 µs–1 ms; time-optimal surgery is realistic for us where fast platforms are reaction-limited. This is the honest "why slow is fine" line. |
| **classical competition** | every simulation use case must be stated as beyond what DMRG / tensor networks reach, or the HPC centre asks why. |
| **IP and team** | Gate 0 includes an IP agreement with Hasselt/CTU (field-of-use licence or joint patents), a scientific co-founder with an NV lab, and named leads for fab, 77 K CMOS and QEC/decoding. Without these there is no round. |
| **funding instruments** | one platform, two decks: civil (EuroHPC, Horizon, Chips Act, national programmes) and defence (EDF, NATO DIANA), never mixed in one proposal (no double funding). European public bodies do not sign LOIs; they run testbed calls, pre-commercial procurement and innovation partnerships with acceptance criteria. |
| **planning vs pitch case** | present both timelines with the same gates: planning case sequential 5–8 years; compressed 36–48 months as upside. |
| **competitors** | include IQM (USD 1.8 B) and Pasqal (USD 2.0 B), the EU vendors already in EuroHPC sites, not only Starling and Magne. |
| **fallback** | the wired N@C₆₀ variant and SiC have no logical-qubit numbers until AlphaQChip is re-run on measured parameters; the fallback pitch does not yet exist and we say so. |

## 3. The pitch

**One line.** A fault-tolerant quantum partition for a national computing centre: one diamond chip in a
liquid-nitrogen rack, slow per logical step but wider than any planned machine, at a fraction of the cost
per logical qubit. The concept is published (Yao et al. 2012); the moat is the engineering we have to earn.

**Five claims, each tagged.**

| claim | number | status |
|---|---|---|
| Width. One chip holds 200–2,200 stored logical qubits at month 27, ~22,000 stored / ~1,500 computing at month 36 | 450 cells per logical qubit at p = 3×10⁻⁴, d = 15; stored ÷ d for computing | [N], first-order; conditional on experiments 1–7; cells per logical qubit to be recomputed with measurement error and yield |
| Deployable. 77 K on nitrogen, 1 T permanent magnet, rack, standard CMOS, no helium | LN₂ cooldown in hours; watts at the chip, hundreds of watts at the wall | [A] design; CMOS at 77 K [M, established] |
| Slow but wide. 60 µs–1 ms per logical layer; width and parallel runs do the work | per round 60–1,000× slower than superconducting; per layer 1.2–50× | [N]; Fowler 2012 / Litinski 2019 [M] |
| Chemistry at scale. FeMoCo-class (2,142 logical qubits, 5.3×10⁹ Toffolis [M]) in days on a 10⁸-cell chip; hours with a certified gap and ~10⁹–10¹⁰ cells | 0.4–6 d single copy at 60 µs rounds | [N]; gap uncertified [A] |
| Built on measured European results | electrode readout of a single NV, fidelity 0.995 (Nesládek group, Hasselt/CTU Kladno, arXiv:2603.16502) | [M], at room temperature; our requirement at 77 K is experiment 2 |

**What we do not claim.** Novelty of the concept (Yao 2012); any working qubit, gate or memory of our own
(none of the seven experiments has been run; items 4–6 have no precedent; probability all pass: Low);
speed; optimisation or ML advantage (none on any hardware); networking (no coherent photon link above
~10 K; one chip per machine, which an on-premise buyer reads as a feature); room temperature; 10⁵ logical
qubits or FeMoCo in hours within 48 months; the compressed timeline as the expected case; market numbers
as ours; profitability before the 2030s (no vendor is profitable; returns come through valuation and
grants). Cryptanalysis is never a product or a slide; at most a capability discussed with government
counterparts under contract.

**Why 77 K, argued on our own axes.** Versus 4–10 K: no helium, no dilution refrigerator, hours not days
per cooldown, standard CMOS on the chip, nitrogen at €0.1–0.5/L; the price is no photonic interconnect
and a harder T₂ requirement near electrodes. Versus 300 K: NV T₁ is 10 s at 77 K against 5.7 ms at 295 K
[M-based], so the cell error budget closes at 77 K and not at 300 K; and 77 K is the cheapest temperature
that physics allows for this cell.

## 4. Roadmap: one platform, two decks, one stepped claim

Months: compressed case [planning case]. Every gate has a measured deliverable and a kill criterion.

| gate | months | deliverable | kill criterion | money and instrument |
|---|---|---|---|---|
| **0. Partners, IP, physics anchors** (no fab) | 0–3 [0–6] | joint measurement plan with the Nesládek group; IP agreement (field-of-use licence or joint patents) putting results in TSGP; scientific co-founder with an NV lab, plus named fab / 77 K CMOS / decoder leads; DMRG calculation of FeMoCo's gap commissioned; AlphaQChip re-run with measurement error 10⁻² and 90–95 % yield; clock and heat numbers reconciled; diamond ordered from three suppliers | no lab access or no IP path by month 3 [6] | €0.5–1.5 M pre-seed + CZ/SK national grant |
| **1. Readout physics at 77 K** (experiments 1–3, under flood illumination) | 3–9 [6–15] | nuclear-memory readout ≥ 99.2 %; single-NV electrode readout ≥ 0.99, shot ≤ 60–300 µs, charge-stable under flood and bias; two NVs ≤ 20 nm read separately; **joint arXiv paper** | experiment 2 misses 0.99 or 300 µs after two e-beam cycles with no identified fix | €4–10 M seed + Chips Act pilot-line access + national programme (civil deck) |
| **2. Gates, coherence, first logical memory** (experiments 4–6; 4 and 6 start at month 3 in parallel) | 9–18 [15–27] | two-NV gate ≤ 10⁻³ at ≤ 20 nm; 3×3–5×5 always-on lattice at ≤ 10⁻³; T₂ ≥ 20 ms at ≤ 10 nm or ≥ 150 ms at 20 nm below electrodes; first d = 3 memory with logical error below physical | gate error > 10⁻³ after four fab cycles, or T₂ within 10× of today's shallow-NV values after two diamond growth cycles | **€20–40 M Series A sized to this gate** + Chips Act grant (QuantumDiamonds precedent: €76 M of €91 M) |
| **3. Yield and scale** (experiment 7) | 18–27 [27–42] | ordered 20 nm array ≥ 90–95 % working cells; 10⁵–10⁶ cells = 200–2,200 stored logical qubits; logical error falling d = 3 → 5 → 7; **decoder keeping pace with the round at 10⁵–10⁶ cells** (its own kill criterion) | yield < 90 % after six fab generations; logical error not falling with d; decoder behind the round | €20–50 M Series B + EuroHPC/NQCC-class testbed procurement (€5–33 M band) with an acceptance test: logical error per round falling d = 3 → 5 → 7 on the customer's site |
| **4. 10⁷-cell chip, first HPC pilot** | 27–36 [42–60] | ~22,000 stored / ~1,500 computing logical qubits; QEC round inside 60 µs–1 ms; readout at GB/s; multi-tenant partition demonstrated; sovereign anchor negotiated on the **defence deck** separately | round above 1 ms at scale; no funded pilot | €20–50 M + anchor contract (bull case: 6–10 systems/yr at €40 M) |
| **5. 10⁸-cell chip, product system** | 36–48 [60–96] | first FeMoCo-class run in days; 2–4 systems/yr at €25 M (base case) | no paying system by month 48 [96] | system pre-payments, Series C; target 30–50 % non-dilutive over the programme |

Lean path: Gates 0–1 only (€5–12 M), which is also the only path that converts [N] into [M].
Reversibility: Gates 0–2 [Reversible]; the deck split and the IP structure [Hard to Reverse].

## 5. Dream use cases, ranked by plausibility

Each must beat what DMRG / tensor networks already do, or it is not a sale.

| # | use case | why this machine | needs | who pays | plausibility |
|---|---|---|---|---|---|
| 1 | **Multi-tenant fault-tolerant partition** for a national HPC centre: many concurrent 10²–10³-logical-qubit jobs scheduled like GPU nodes | width is the product; one chip per machine is fine for independent jobs | Gate 4 chip | EuroHPC hosts, national labs | grounded |
| 2 | **National QEC and decoder testbed at scale** (~10⁶ code patches, GB/s–TB/s syndromes) | only a wide machine produces this load; the classical half runs on the centre's own compute | Gate 3 | national quantum programmes | grounded |
| 3 | **Spin and lattice models beyond tensor networks**: 2D Hubbard-type models at dopings and sizes where DMRG fails, frustrated magnets, real-time dynamics | wide, moderately deep; many parameter points in parallel; hours to days | Gate 3–4 | materials and condensed-matter groups, HPC centres | grounded |
| 4 | **Teaching and workforce machines** (d = 3–5 class, a rack on nitrogen) | the only fault-tolerant hardware a university can own | Gate 2–3 | education ministries, universities | grounded |
| 5 | **Catalyst and metalloenzyme chemistry** (FeMoCo-class: nitrogenase, cytochrome P450, hydrogenases) in days | 2,142 logical qubits fit; no 2029–2031 competitor fits them at all | Gate 5 chip (10⁸ cells); hours need a certified gap and 10⁹–10¹⁰ cells | agrochemical, pharma, energy via HPC centres | stretch |
| 6 | **Batch chemistry ensembles**: many molecules, geometries, basis sets at once | independent runs are the native workload of a wide, slow machine | Gate 4–5 | pharma, chemicals | stretch |
| 7 | **Error-corrected storage partition**: long-lived logical states for long workflows | nuclear memories, cheap idle state at 77 K | Gate 3 | platform feature; later standards bodies | stretch |
| 8 | **Sovereign on-premise accelerator** in an air-gapped facility (defence deck only) | no helium logistics; one rack; one chip | Gate 4 | EDF, NATO DIANA, ministries | stretch |
| 9 | **Wide shallow many-body dynamics**: quenches across 10³–10⁴ logical qubits | shallow circuits pay the slow layer only a few times | Gate 4–5 | physics programmes | stretch |
| 10 | **f-electron and nuclear-materials chemistry** (actinide ligands, waste forms, radiation-damage sub-problems) | strongly correlated; on-premise siting suits the programmes | Gate 5 | nuclear and fusion institutes | stretch |
| 11 | **Statistical quantum computing as a pattern**: trading depth for parallel copies (gap-limited estimation, √N phase estimation) across any depth-bound algorithm | the one platform where copies are cheaper than depth | Gate 5+ | research; later all users | speculative |
| 12 | **Materials-screening pipelines** at jobs per day, classical loop on the host | pure width play | Gate 5 | materials, energy | speculative |
| 13 | **Passively cooled quantum memories off-grid** (radiative cooling reaches ~80–100 K in space; a nitrogen dewar in the field) | 77 K is the first fault-tolerant operating point that passive or trivial cooling reaches | far | agencies | speculative |

Not on the list: optimisation and ML with quadratic speedups (no advantage on any hardware); networked or
distributed quantum computing at 77 K; cryptanalysis (government capability only, under contract).

## 6. Second opinion

| dimension | confidence | reason |
|---|---|---|
| technical rigour | Medium | the panel caught and we resolved the headline/roadmap gap, the clock ratio, the T₂-vs-pitch law and the factory sizing; two numbers remain open (cells per logical qubit with measurement error and yield) and the gap Δ is uncertified |
| business viability | Medium | HPC centres are the buyer class that buys; the comp set prices it; grants cover 30–50 %; but no round closes before measured experiments 1–3, owned IP and a named team |
| risk / blind spots | Medium | experiments 4–6 have no precedent (T₂ ≥ 20–150 ms under electrodes is the hardest number); the deck split must hold; fallback pitch does not exist yet |

Three challenges: (1) a EUR 17 k company must become a team with an NV lab before any gate; (2) the
Series A proof point is a slope (logical error falling with d) shown while Magne (50 logical) is already
delivered; (3) "beyond DMRG" has to be demonstrated, not asserted, for use cases 3 and 5.

## 8. Quantivex adapted to the platform: what it adds, and what one year buys (added 2026-10-25)

**What Quantivex is today** (CTO Vineet Kumar's tool): calibration-driven selection of physical-qubit
chains on IBM chips plus a small VQE, with an LLM choosing among tools; its own documents claim no edge
over Qiskit's default layout. The LLM is not the value; the calibration-aware optimiser is.

**What "Quantivex-D" (diamond) would be**: the software half of the moat, i.e. the control stack the
roadmap needs anyway, built around one idea: on a chip with 10⁷ cells we choose which 10⁶ to use.
1. Calibration ingestion from electrode readout per cell: readout fidelity and shot time, charge stability
   under flood, T₁/T₂, ¹³C couplings (A∥, A⊥), dipolar J to neighbours, Stark coefficient.
2. Cell scoring and selection; dead and weak cells excluded or demoted to ancilla.
3. Adaptive surface-code layouts around defects (super-stabilisers; Auger et al. 2017; Nagayama et al.
   2017) and per-cell-weighted decoding (PyMatching edge weights from calibration).
4. Per-cell pulse tables for the memory gates (random ¹³C couplings): the "image-sensor calibration" job.
5. A chip-scale simulator (Stim) that turns measured calibration into predicted logical error before
   any layout is committed; our Kingston run is the prototype.
6. The multi-tenant partition scheduler for the HPC product.

**Evidence that selection matters** [N, this project]: on IBM Kingston calibration data, the best d = 3
repetition-code chain had 4.0×10⁻⁴ logical error per round against 5.1×10⁻³ for a bottom-10 % chain
(13×); the best d = 5 chain 1.7×10⁻⁵. A 156-qubit chip offers hundreds of chains; a 10⁷-cell diamond
offers effectively unlimited choice, so selection is far stronger here.

**Quantified gain** [N, lognormal spread of cell errors, p_L = 0.1 (p/p_th)^((d+1)/2), target 10⁻¹²]:

| median cell error | spread σ | cells per logical qubit, all cells | keep best 90 % | keep best 70 % |
|---|---|---|---|---|
| 3×10⁻⁴ | 0.5 | 450 (d = 15) | 450 | 338 (d = 13) |
| 3×10⁻⁴ | 1.0 | 578 (d = 17) | 450 | 338 |
| 1×10⁻³ | 1.0 | 1,682 (d = 29) | 1,058 | 722 (d = 19) |
| 3×10⁻³ | 1.0 | 10,082 (d = 71) | 4,418 | 2,178 (d = 33) |
| 5×10⁻³ | 1.0 | **above threshold** | 15,138 | 5,202 (d = 51) |

Reading: when cells are good, selection saves 25 %; when physics lands near threshold, which is the
likely first situation, it is the difference between a dead chip and a working one (4.6× fewer cells at
median 3×10⁻³; from "nothing" to a machine at 5×10⁻³). At fixed d = 15, a 1.5× lower effective p lowers
logical error 25×; 2× lowers it 256×. Quantivex-D is insurance against the early physics, and it brings
the first logical memory forward when cells are mediocre.

**What it cannot do**: create a 20 nm gate at 10⁻³, a T₂ of 20–150 ms under electrodes, readout at 77 K
or ordered placement. Software selects among cells that exist.

**What one year buys, with capital not a constraint** (absorbable spend in year 1: ~€20–40 M; hiring is
the floor):
- **Software, completely**: Quantivex-D as a full stack (items 1–6), running on simulated chips and on
  the partner lab's measured cells by month 12; 5–10 engineers plus AI; thinking-bound, so it compresses.
- **Physics, half**: Gates 0–1 complete (readout at 77 K measured, joint paper), experiments 4 and 6
  started at month 3, first two-NV gate attempts and a 10–100-cell array by month 12; a d = 3 logical
  memory at month 12 only with zero surprises (compressed plan says 15–18).
- **The machine: no.** Diamond growth (2–4 months), two to four fab generations for experiments 4–7 and
  the yield learning are not purchasable; the 10⁷-cell chip stays at month 36 [42–48 with one surprise].

**What the one-year package is worth at the Series A**: the slope the judges asked for, measured on our
own process (logical error vs distance from real calibration data through Quantivex-D, the yield → overhead
curve, the stack already controlling real cells), rather than a number from a model. Division of labour:
the CTO's team owns Quantivex-D; the scientific co-founder owns the NV lab and experiments 1–7.

## 9. Fast-track demonstration: a SaxonQ-class register at 77 K (user question, 2026-10-26)

**Yes for the cell, no for the architecture.** SaxonQ (and XeedQ, Quantum Brilliance) ship
single-NV registers at room temperature: one electron spin plus a few nuclear spins, optical readout,
no error correction. Cooling that same cell to 77 K changes the physics by orders of magnitude
[M-based]: NV electron T₁ 5.7 ms → 10 s; T₂ with decoupling up to 0.6 s (Bar-Gill 2013, ensemble);
nuclear memories limited by electron flips get correspondingly longer. Nothing about cooling needs
the Leipzig patents (no nanoscale conductors) and any NV lab with a liquid-nitrogen optical cryostat
can do it.

**What becomes demonstrable early**

| milestone | what it is | months | cost | what it proves |
|---|---|---|---|---|
| A. the 77 K register | a single NV with ¹⁵N and 2–4 ¹³C memories, T₁/T₂ of electron and nuclei, nuclear-memory readout ≥ 99.2 % (experiment 1), gate fidelities with the long coherence | 3–6 | EUR 0.15–0.4 M (partner cryostat) | the operating point, with our own measured numbers; a head-to-head "same cell, 77 K, 100–1,000× coherence" against the room-temperature machines |
| B. **a logical qubit in one cell at 77 K** | repeat the Delft fault-tolerant logical-qubit operation on an NV nuclear register (Abobeih et al. 2022, done at 4 K with resonant readout) at 77 K, using nuclear-assisted repetitive readout or electrode readout instead of resonant optics | 9–15 | EUR 0.5–1 M | plausibly the first fault-tolerant logical-qubit operation in diamond at liquid-nitrogen temperature; the cell half of the architecture, measured |
| C. two cells coupled at 77 K | NV pair ≤ 20 nm with a gate (experiment 4) | 9–18 | in the decisive package | the first inter-cell result; where the architecture starts |

**What it does not accelerate.** Experiments 4–7 (gate at ≤ 20 nm, the always-on lattice, coherence
under electrodes, ordered placement) and everything after them: cooling a single register says nothing
about them. Milestone B is a cell demonstration that does not scale on its own (one logical qubit per
NV, no inter-cell gates); its value is credibility and the readout number, not capacity.

**Dependencies.** Milestone B hinges on experiment 1: at 77 K there is no resonant single-shot
optical readout, so the logical qubit needs ≥ 99.2 % nuclear-assisted repetitive readout (Neumann
2010 style) or the electrode readout of experiment 2. Both are already in Gate 1.

**Partnership angle.** A SaxonQ or XeedQ register plus our 77 K kit is a natural first joint
experiment with Leipzig (consortium logic of the IP note §3), and the same demo on DiagnostiQS's
platform is the Czech route. Either way the result must be measured under an IP agreement that puts
the 77 K data in TSGP.

Decision: add milestone A to Gate 1 as its first deliverable and milestone B as the Gate 1 → 2
bridge; they are the cheapest measured results the company can own. [Reversible]

## 7. Decisions

1. Pitch = data-centre fault-tolerant partition; sovereign is the second deck; sensing is dropped as a
   product (kept only as a possible process-learning side line with no revenue in the plan). [Reversible]
2. Headline = the stepped claim; "10⁴–10⁵ logical qubits" and "FeMoCo in hours" leave every external
   document. [Reversible]
3. Gate 0 this quarter: Nesládek conversation and IP term sheet; DMRG gap job; AlphaQChip re-run for
   measurement error and yield; scientific co-founder search. [Reversible]
4. Fundraising lens: pre-seed €0.5–1.5 M now on Gate 0–1; seed €4–10 M on partner data; Series A
   €20–40 M on measured experiments 1–3 and owned IP. Grants target 30–50 % of the programme.
