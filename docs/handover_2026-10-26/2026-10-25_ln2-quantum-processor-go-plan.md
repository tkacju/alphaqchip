# Going all-in on the liquid-nitrogen quantum processor (NV cells + N@C₆₀ wires)

Date: 2026-10-25.
- Basis: the near-room-temperature study, PR #19
  (`outputs/2026-10-19_near-rt-molecular-architectures.md`,
  `QChipAlpha-verify/docs/near_rt/README.md`), and the earlier phases (#12–#20).
- Status: a design that closes on paper from measured inputs. Nothing has been measured for this
  project, and nothing is externally reviewed.

## Three-line summary

1. **On paper it closes at liquid-nitrogen temperature with margin.** At 77 K and 1 T (a
   permanent magnet, no superconducting coil):
   - cell operations sit at 1.1×10⁻³ against the network threshold of 8.2×10⁻³ (7× margin);
   - molecular links sit at 1.3–2.6 % against 10 % (4–8×).

   Three unmeasured facts decide it, and each has a cheap test (below).
2. **It beats helium machines on cost, power, footprint and wiring; it loses on speed and
   proof.**
   - QEC rounds take milliseconds, roughly 10⁴× slower than superconducting chips.
   - Helium machines already show error-corrected memories; this is still a model.
   - The niche is open: no one claims fault tolerance at 77 K. Room-temperature NV companies
     (SaxonQ, Quantum Brilliance) build small processors without error correction.
3. **Go, in gated steps:**
   - two decisive measurements first (~€30–60k, 6–12 weeks, partner labs), with a provisional
     patent filed before any public talk;
   - then a two-node 77 K demonstration (~€0.5–1.5M);
   - then a network-code memory (~€5–15M).

   Every gate has a kill or pivot criterion.

## 1. Is it better than the helium machines?

| | superconducting, dilution refrigerator | **this design (target)** | room-temperature NV start-ups |
|---|---|---|---|
| qubit temperature | ~10–20 mK | **77 K** (ceiling 118 K at 1 T, 142 K at 3 T) | 300 K |
| cooling | dilution refrigerator (He-3/He-4), tens of µW at 20 mK, large and costly | **liquid-nitrogen dewar or desktop Stirling cooler, ~10 W-class at 77 K** | none |
| wiring and control heat | the scaling bottleneck | relaxed: watts are available, so cryo-CMOS can sit next to the chip | not an issue |
| error correction shown | below-threshold surface-code memory (Google, 2024–25) | **none: a paper design** | none (small NISQ processors) |
| speed (QEC round) | ~1 µs | ~10 ms (gates 2.1 ms each); ~3 ms with optimal-control gates | – |
| qubits built | 100+ | 0 | 4 to >10 (company claims) |

**Verdict.** If it works, it is better wherever cost, power, deployability and scaling of the
wiring matter: a fault-tolerant node that fits next to a server rack. It is not better in speed,
and it is not proven. Do not sell it as "faster than Google". Sell it as "fault tolerance
without helium".

## 2. The design point to bet on: 77 K, 1 T, liquid nitrogen

| element | choice | why |
|---|---|---|
| cells | NV centre + its ¹⁵N (communication qubit) + 2–4 ¹³C forming protected pairs (memory) | the NV electron T₁ is ~10 s at 77 K (5.7 ms at 295 K, Cambria 2023 law), so nuclear memories survive the ms readout |
| wires | chains of N@C₆₀ at 2–3 nm spacing, alternating species, driven by global pulses (no single-molecule addressing) | ~1000× faster per hop than implanted dark-spin chains (Yao et al. 2012) |
| error correction | noisy-network surface code with link purification (Nickerson, Li & Benjamin 2013) | tolerates ~10 % link error if cell operations stay ≤ 0.82 % |
| cooling | liquid nitrogen first (lab), single-stage Stirling cooler (product) | 77 K gives a 7× cell margin; 118 K is the 1 T ceiling |
| magnet | 1 T permanent (Halbach) magnet | 3 T (142 K ceiling) would need a superconducting coil, i.e. a 4 K stage: it breaks the story |
| readout | non-resonant repetitive readout of the ¹⁵N, with a solid immersion lens | resonant NV readout needs ≤ ~10 K |

**Numbers** (PR #19 models; [M] measured input, [N] computed, [A] assumed):

| quantity | 77 K | ceiling |
|---|---|---|
| NV cell error per operation (k = 12 DD gates, 1 T) [N] | 1.1×10⁻³ (A⊥ 6 kHz, 2.1 ms gate) | 0.82 % reached at 118 K |
| N@C₆₀ link, 100 nm, 3 nm spacing, deuterated matrix [N] | 2.6 % | 10 % reached at 153 K |
| N@C₆₀ link, 50 nm [N] | 1.3 % | 210 K |
| N@C₆₀ electron T₁ [M law] | 3.3 ms (174 µs at 295 K) | – |
| required ¹⁵N readout fidelity [A → to measure] | ≥ 99.2 % in ~1.5 ms | room temperature today: 92–96 % |

## 3. What must be true: three bets, each with a cheap test

| # | bet | today | cheapest decisive test | kill or pivot if |
|---|---|---|---|---|
| B1 | NV ¹⁵N repetitive readout ≥ 99.2 % in ≤ ~2 ms at 77 K and 1 T | 92–96 % at room temperature (Neumann 2010, Dréau 2013); 77 K unmeasured | one NV laboratory with an optical cryostat, 1–3 months | < 98 % after optimising the field and the solid immersion lens → pivot to the 4–10 K island or a cooled sensing product |
| B2 | N@C₆₀ coherence at its T₁ limit in a proton-free matrix at 77–200 K, and photostable next to 532 nm light | T₂e 7.6 µs at 295 K (protonated derivative); signal lost under the NV laser at 300 K (Pinto 2020) | one pulsed-EPR week, €10–20k (T₁e, T₂e vs temperature; with and without light) | link error > 10 % at 77 K, or the light destroys the spin → use single-molecule or dimer couplers between denser NVs (fallback in #19) |
| B3 | short ordered N@C₆₀ chains (5–50 molecules, alternating species) | do not exist; N@C₆₀ forms at 10⁻⁵–10⁻⁴ per C₆₀ | a chemistry feasibility study (templates, supply, ¹⁵N labelling), 2–3 months, desk plus one chemist | no route to ordered chains → fallback: single molecules or dimers as couplers; the architecture shrinks to dense NV pairs |

**Order:** B2 is the cheapest and fastest, then B1, which is the most decisive. B3 runs in
parallel as desk work.

## 4. The Silicon Valley playbook (ambitious, but every claim stays true)

1. **One sentence:** "Fault-tolerant quantum computing in a liquid-nitrogen dewar."
   Molecular wiring is the moat; NV cells are the proven part.
2. **Make the decisive experiments the launch.**
   - B2 in the first month, B1 within a quarter.
   - File a provisional patent first. Publish fast after that: a preprint plus the data, so the
     claim is verifiable.
3. **Rent, don't build.** Run the first year in partner labs (an EPR facility, an NV group with
   a 77 K optical cryostat). Buy no fab and no cryostat until B1 and B2 are green.
4. **Turn AlphaQChip into the compounding engine.**
   - Every measurement goes into the claim registry, and the strict evaluation tells you what
     to measure next.
   - It is also a product: "we tell hardware teams which material to bet on, auditably".
     That gives bridge revenue and credibility with investors.
5. **Put Quantivex on our hardware.** Its idea is to pick the best qubits from calibration
   data. Here that means picking the NV cells with the best readout and coherence, which is
   exactly the lever that moves the 118 K ceiling. Ask Vineet's team to adapt it as the
   calibration and selection layer of the 77 K testbed.
6. **Name the moonshot levers.** They are engineering problems with known physics:
   - optimal-control electron–nuclear gates (k = 2), which move the ceiling to ~203 K (at 3 T);
   - 10× brighter NV readout (nanophotonics), which moves it to ~269 K.

   Hire for them once B1 and B2 pass.
7. **Hire three people:**
   - an NV experimentalist (cryogenic confocal);
   - an endofullerene chemist (¹⁵N labelling, oligomers);
   - a quantum-control engineer (optimal control).

   Founders keep design, modelling and funding.
8. **Raise on de-risked milestones:**
   - now: angels plus grants (national programmes; EU EIC Pathfinder with an academic
     consortium);
   - seed: after the two-node 77 K result.

   Never raise on the model alone; raise on "B1 and B2 measured green".

## 5. Milestones and budget (orders of magnitude; no quotes requested yet)

| gate | when | what | budget | pass criterion |
|---|---|---|---|---|
| G0 | weeks 0–2 | provisional patent; export-control screen of partners; data-sharing agreements | €5–15k | filed, screened |
| G1 | weeks 2–8 | B2: N@C₆₀ T₁e/T₂e at 77–200 K, proton-free matrix, with and without 532 nm light | €10–20k | link model ≤ 10 % at 77 K, no photodestruction |
| G2 | months 1–4 | B1: ¹⁵N repetitive readout at 77 K, 1 T, solid immersion lens | €20–40k (partner time, samples) | ≥ 99.2 % in ≤ 2 ms (≥ 98 % keeps a reduced-margin path) |
| G3 | months 3–12 | two NV cells linked through a molecule, single or chain, at 77 K: state transfer or entanglement | €0.5–1.5M | link fidelity ≥ 90 % (the purification input) |
| G4 | years 1–3 | network-code logical memory (a few cells) at 77–120 K | €5–15M | logical error falls with code size |
| G5 | years 3–5 | product node: Stirling-cooled, rack-sized | Series A+ | – |

**Lean path:** only G1, one EPR week at €10–20k. It alone keeps or kills the molecular wiring.

## 6. Risks and how each is handled

| risk | handling |
|---|---|
| B1 fails (readout < 98 % at 77 K) | pivot to 4–10 K (island v2, pulse-tube cooler: still no dilution refrigerator) or to a cooled sensing product |
| B2 or B3 fails (molecules decohere or cannot be ordered) | fallback couplers (single molecules or dimers); or NV-only cells with photonic links (those need ≤ 10 K) |
| speed (ms rounds) | target memory and networking nodes first; optimal-control gates (k = 2) cut rounds ~6× |
| NV incumbents (Delft/QuTech, SaxonQ, Quantum Brilliance) | differentiation is temperature (77 K) plus molecular wiring plus a fault-tolerance path; NV-at-room-temperature start-ups have none |
| IP and prior art (Yao 2012 dark-spin chains, Nickerson 2013 network code, Benjamin–Lloyd global control) | novelty is the combination and the 77–150 K regime; run a freedom-to-operate and novelty search before filing; never present the network code or the spin-3/2 code as ours |
| export control (the C9H8O derivative paper has NUDT authors, US Entity List) | public literature only; EU synthesis partners; screen every partner |
| narrative ("the molecules are just wiring") | lead with the system claim, not the molecule; the wiring is the hard-to-copy part |

## 7. Second opinion

| dimension | first pass | after revision | reason |
|---|---|---|---|
| Technical rigour | Medium | Medium | Measured T₁ laws and validated readout and leakage models. But k, the 99.2 % readout and the link model are assumptions or analytic; the network threshold is quoted (Nickerson 2013), not recomputed |
| Business viability | **Medium-Low** | Medium | First pass: a slow machine, molecules demoted to wiring, NV incumbents, a two-founder team. Revised by adding bridge revenue (the AlphaQChip evaluation service), Quantivex as the testbed selection layer, and gating spend so that < €60k buys the go/no-go |
| Risks and blind spots | Medium | Medium | Ordered molecular chains are the biggest unknown and are chemistry, not engineering. The 1 T permanent-magnet point gives up the 142–203 K variants |

The three most important challenges:

1. **B1 decides everything.** Without ≥ 99.2 % cell readout at 77 K the network threshold is
   missed, whatever the wiring. Get an NV group's 77 K data before any other spend after G1.
2. **Ordered N@C₆₀ chains do not exist.** Plan the fallback (single-molecule couplers between
   NVs about 5–10 nm apart) from day one. It keeps most of the story.
3. **"Better than helium" must stay precise:** cheaper, simpler, scalable wiring, but slower and
   unproven. Overclaiming speed would damage credibility with technical investors.

## 8. Decisions

- Make the 77 K NV–fullerene network the primary track. Keep island v2 (4–10 K) as the fallback
  and transient-triplet registers (room temperature) as research. [Reversible]
- Spend nothing beyond G0–G2 (≤ €60k) before B1 and B2 are measured. [Reversible]
- File a provisional patent before any public presentation of the architecture. [Hard to
  Reverse: public disclosure first would forfeit novelty]
- No fabrication or single-molecule spend before G2 passes. [Hard to Reverse] if started.

## 9. Fundraising lens

- **Helps:**
  - "fault tolerance without helium; liquid nitrogen";
  - a quantitative design engine that already names the decisive measurements;
  - gated, cheap de-risking.
- **Hurts:** ms-slow rounds; no hardware yet; molecules as wiring; NV incumbents.
- **Pitch line:** "We designed a fault-tolerant quantum architecture that runs at liquid-nitrogen
  temperature. Two measurements costing under €60k decide it, and we are running them."
- **Avoid:** "room-temperature quantum computer", "faster than Google", "proven".

## Sources

- Near-RT study, PR #19, and its sources:
  - Cambria et al. 2023 (NV T₁ law);
  - Chen 2026 (N@C₆₀-C₉H₈O T₁ law);
  - Nickerson, Li & Benjamin, Nat. Commun. 4, 1756 (2013);
  - Yao et al., Nat. Commun. 3, 800 (2012);
  - Neumann et al., Science 2010 and Dréau et al., PRL 2013 (NV nuclear readout);
  - Pinto et al., Nat. Commun. 2020 (N@C₆₀ under the NV laser).
- Abobeih et al., Nature 2022 (NV fault-tolerant logical qubit at 4 K).
- Room-temperature NV companies:
  - SaxonQ systems release (company claims, July 2026);
  - Quantum Brilliance, US$20M raise and mobile-quantum-computer contract (2024);
  - overview by The Quantum Insider (July 2026).

## 10. What success at 77 K would be worth (added 2026-10-25)

**Short answer.** Very valuable as a scientific first and as a platform, and valuable as IP.
On its own it is not a competitive general-purpose computer: that needs scale, addressing and
speed that the experiments do not test.

| gate passed | what you would hold | who values it | kind of value |
|---|---|---|---|
| G1 | first data on N@C₆₀ coherence under NV light at 77–200 K | molecular-qubit and EPR community; our model | modest: a paper, and a de-risked wire |
| G2 | NV nuclear readout ≥ 99.2 % outside 4 K (room temperature today: 92–96 %) | the whole NV field, sensing and computing | significant: a high-impact paper, readout IP, NV-at-77 K as a platform |
| G3 | the first molecular spin wire between two solid-state qubits | investors, large quantum and diamond companies | high: defines a seed round |
| G4 | the first fault-tolerant memory without helium in a solid | the whole field, strategic acquirers | very high: category-defining; licensing or acquisition interest |

**What it still would not give you:**
- **Speed.** Rounds of ~10 ms (~3 ms with optimal-control gates) mean ~0.1 s per logical
  operation at code distance 10–20. IBM's public 2029 target is 10⁸ operations on 200 logical
  qubits (Starling, announced 10 June 2025). A 10⁸-operation run would take months here, less
  with parallelism. That is the same speed class as atoms and ions, so it does not disqualify
  the platform, but scale must come from parallelism.
- **Addressing at scale.** Links must stay ~50–100 nm long (2.6 % at 100 nm), below the optical
  diffraction limit. Reading many cells needs sub-diffraction (spectral or super-resolution)
  addressing. That is hard engineering, though not new physics.
- **Fabrication yield.** Deterministic NV centres with their ¹³C pairs; N@C₆₀ supply
  (10⁻⁵–10⁻⁴ per C₆₀); ordered chains.
- **Where the cost advantage counts.** Cooling hardware drops from dilution-refrigerator scale
  to a dewar or a desktop cooler. At very large scale, electronics, optics and fabrication
  dominate the cost, so the advantage matters most for small and mid-size, mobile or edge
  machines.

**Where demand already exists:**
- government and defence programmes for machines without helium (e.g. the German
  Cyberagentur's mobile quantum computer contract with Quantum Brilliance, 2024);
- research groups that cannot run a dilution refrigerator;
- licensing or acquisition by larger quantum, diamond and semiconductor companies.

**The bigger upside.** A working 77 K device validates the model that predicted it. That makes
the 150–270 K levers credible: optimal-control gates and brighter readout. ~200 K is
thermoelectric-cooler territory, with no moving parts.

**Recommendation.** Yes, pursue it. Finding out costs < €60k (G1–G2), and the value if G2–G4
pass is category-defining. Build the business on three things: IP and licensing; a
helium-free fault-tolerant node for agencies and research; the design-engine service. Do not
build it on out-computing superconducting machines. Confidence: Medium.

**What would invalidate this:**
- sub-diffraction addressing at 50–100 nm proves impractical;
- the large players make cooling cost irrelevant through integration;
- NV fabrication yield caps arrays below ~100 cells.

**Second opinion.**
- Technical: Medium. Success at G4 does not imply scalability; addressing and yield are untested.
- Business: Medium. A clear niche and acquirer interest; the timing against the 2029 roadmaps is
  tight.
- Risk: Medium. Speed and scale are the blind spots.

No dimension scored Low.

## 11. If every other concern is solved: is speed intractable? (added 2026-10-25)

**No.** Speed becomes the main remaining weakness, but it is a dial, not a wall.
- What sets it: gate time (k / A⊥ of the electron-nuclear coupling) and readout time (photon
  collection).
- The two are linked through the PR #19 leakage law, leak ≈ c N (A⊥ / γB)². Brighter readout
  means fewer repetitions N, which allows a stronger A⊥ and so faster gates for the same leakage.

**Rough scalings** (my estimate from the leakage law, not a full model run). One logical
operation ≈ 15 rounds (d = 15), sequential.

| scenario | QEC round | 10⁸ logical ops | RSA-2048 (Gidney 2025: < 1 week at 1 µs cycles) |
|---|---|---|---|
| today's design (k = 12, 1 T, 0.3 photons/shot) | ~9.5 ms | ~165 days | ~180 years |
| optimal-control gates (k = 2), 1 T | ~2.8 ms | ~49 days | ~55 years |
| k = 2 + 10× brighter readout | ~0.57 ms | ~10 days | ~11 years |
| … + 3 T (needs a superconducting coil on the cryocooler) | ~0.29 ms | ~5 days | ~6 years |
| … + 100× (cavity-enhanced) readout | ~0.06 ms | ~1 day | ~1 year |

**Reading.**
- The realistic floor at 77 K is ~50–300 µs per round: 50–300× slower than superconducting
  chips, in the same class as neutral atoms and trapped ions.
- Resonant µs readout needs ≤ ~10 K.
- Fast enough for memories, network nodes, sensing and chemistry- or materials-scale algorithms
  (10⁶–10⁸ logical operations: hours to days).
- Too slow for cryptography-scale runs unless massively parallel. The RSA column assumes runtime
  scales with cycle time at a fixed qubit count.

**Also left, if everything else is solved:**
- the physical-qubit overhead of the noisy-network code;
- the cost of magic states (shared by all platforms, slower here);
- module-to-module links: coherent NV photons need ≤ 10 K, so at 77 K one chip must hold the
  machine, or a new interconnect is needed.

Slow cycles do make real-time decoding easy.

## 12. The end state with the best engineering (added 2026-10-25)

All numbers come from the PR #19 models and the speed scalings of section 11: model ceilings,
not measurements.

| property | engineering maximum | what limits it |
|---|---|---|
| operating temperature | **~200–220 K**, with large margins at 77 K | cells could reach 269 K (k = 2, 3 T, 10× readout); the N@C₆₀ links cap the system at ~210–220 K (50–100 nm, 2–3 nm spacing, deuterated matrix) |
| error margin at 77 K | cells ~7×10⁻⁵ vs 8.2×10⁻³ (~100× below threshold); links 1.3–2.6 % vs 10 % | the links set the overall margin |
| QEC round | **~60–300 µs** | non-resonant NV readout (photon statistics); hyperfine speed limit t ≥ 1/(2A) |
| 10⁸ logical operations | ~1–5 days (sequential, d = 15) | round time |
| size | dense on chip (cells every 50–100 nm), but **one chip** | optics and electronics for addressing; no coherent NV photonic links above ~10 K |
| cooling | small cryocooler: Stirling at 77 K; ~200 K is near the edge of multi-stage thermoelectric coolers | – |

**Note (2026-10-25, alternatives round).** The link numbers above assume the #19 2 ms nuclear
bath. A Kanai-law check gives that value for a carbon-only host such as solid C₆₀ (2.07 ms), not
for a deuterated organic matrix (~0.04–0.2 ms). In a deuterated organic host, 100 nm links fail
even at 77 K. So the requirement is "N@C₆₀ chains in a carbon-only host". The same round found
alternatives to the three limits below and the prior art for this architecture (Yao et al.,
Nat. Commun. 3, 800 (2012)); see `outputs/2026-10-25_alternatives-discovery.md`.

**Three hard limits that engineering does not remove:**
1. **Temperature.** N@C₆₀'s room-temperature T₁ (cage-phonon Orbach relaxation) caps the
   molecular links near ~220 K. 300 K needs a different molecular wire with a longer
   room-temperature T₁: a chemistry breakthrough, not engineering.
2. **Speed.** ~tens of µs per round at ≥ 77 K. Microsecond resonant readout needs ≤ ~10 K.
3. **Scale-out.** NV photonic interconnects need ≤ ~10 K. Above that, the machine is one chip,
   unless a new chip-to-chip quantum link is invented.

**Final verdict.** At its engineering maximum this is a solid-state fault-tolerant quantum
processor that runs at ~200 K, or at 77 K with very low logical error. It has ~0.1 ms cycles
(neutral-atom speed), a rack-sized, helium-free form factor, and a size bounded by one chip.

- It would be the most deployable fault-tolerant quantum computer: on-premise and edge, defence,
  research labs, quantum memories, chemistry-scale simulation.
- It would not be the fastest or the largest, and it would not be the codebreaker.
- Its unique claim, if it works, is the only solid-state fault-tolerant design above ~10 K.

## 13. How scalable and how useful in practice (added 2026-10-25)

**Short answer.** Scalable to one chip of roughly **10–1,000 logical qubits**: very uncertain,
and set by the readout architecture. Useful in practice for a niche:
- helium-free fault-tolerant memories and nodes;
- small-to-medium quantum simulation (hours to days per job).

Not for large chemistry, cryptography or quadratic-speedup optimisation.

**What limits scale.** Rough figures, stated assumptions.

| limit | why | outlook |
|---|---|---|
| **readout vs wire length (the #1 risk)** | molecular wires must stay ≤ ~100–300 nm; optical readout resolves cells only ≥ ~300 nm apart | needs one of three unproven routes: a zoned layout (dense data cells, sparse readout cells reached through the wires), frequency (gradient) addressing, or photoelectric readout through nanoelectrodes |
| fabrication yield | NV + suitable ¹³C pairs; ordered chains between chosen NVs | over-provision; failed links are heralded (erasures); choose good cells from calibration (the Quantivex idea) |
| one-chip ceiling | coherent NV photons need ≤ ~10 K, so no chip-to-chip links at 77 K | machine size = one diamond chip (mm–cm) unless a new interconnect appears |
| control and heat | watts of cooling at 77 K; cryo-CMOS can sit next to the chip; global drives are frequency-multiplexed | favourable: better than at mK |
| overhead | links set the margin (~5× below threshold), so memory-grade logical error needs d ≈ 21–25 | ~900–1,250 cells per logical qubit |

**Capacity estimate.** One optical field of view (~150 µm) with a 1 µm readout pitch and 10 data
cells per readout cell holds ~225,000 cells, i.e. ~180–255 logical qubits. A few fields per chip
gives up to ~1,000 logical qubits. Without a sub-diffraction readout solution: ~10–50.

**What it is useful for** (time at 60–300 µs rounds, d = 25, sequential):

| use | needs | fits? |
|---|---|---|
| long-lived fault-tolerant quantum memory; helium-free node | a few logical qubits, seconds of storage | **yes**: the natural first product |
| quantum simulation of spin and lattice models (the usual early-advantage targets; super-quadratic speedups, Hoefler, Häner & Troyer, CACM 2023) | ~10² logical qubits, ~10⁶–10⁸ non-Clifford gates (commonly cited order; not re-verified here) | **plausible**: hours to days per run, if ~100–200 logical qubits are reached |
| large chemistry (FeMoco: ~2,196 logical qubits, ~6.7×10⁹ Toffolis, Lee et al. 2021) | ~2.7 M cells | **no**: ~4 months to ~1.6 years per run, and beyond one chip |
| cryptography (RSA, ECC) | thousands of logical qubits, ~10⁹+ Toffolis | **no** |
| optimisation and search (quadratic speedups) | – | **no**, on any hardware (Hoefler et al. 2023) |
| error-corrected sensing; research and teaching instruments | small | **yes**: niche |

**Bottom line.** A small, slow, cheap, helium-free fault-tolerant computer.
- Its practical value rises sharply if two things are solved: sub-diffraction readout (capacity
  of 100s of logical qubits instead of tens), and a chip-to-chip quantum link that works at 77 K
  (scale-out).
- Confidence: **Low–Medium** (a long chain of assumptions, all unmeasured).
