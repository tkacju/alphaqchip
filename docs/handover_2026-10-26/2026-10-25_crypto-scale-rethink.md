# Rethink: the cheapest cryptographically relevant NV chip, if the experiments hold

Date: 2026-10-25
Builds on: `outputs/2026-10-25_alternatives-discovery.md` (sections 1A, 10) and the go-plan §11–13.
Numbers: `outputs/2026-10-25_alternatives-discovery/crypto_rethink_scan.py` (+ `.json`, `.log`).

Tags: [M] measured with reference; [N] computed here; [A] assumption; [recalled] a literature
number quoted from memory, to be verified before external use.

## Three-line summary

1. **The cryptographic lens flips the story.** Factoring with run-tradeoffs needs two things our
   platform has in abundance and superconductors do not: enormous qubit density (a 13,000-logical-
   qubit RSA machine is a ~50–180 µm speck of diamond [N]) and many independent machines with no
   quantum link between them (Ekerå–Håstad / Regev: s independent runs, combined classically).
   The three "hard limits" of §12 (speed, one chip, temperature) all stop mattering for this job
   except speed, and speed is bought with depth-optimised arithmetic and parallel chips.
2. **On paper, with the experiments holding plus four unproven engineering steps**, one RSA-2048
   key takes ~1–20 days per run on ~20–30 chips (ECC-256: hours to a day), for an order of
   €30–100 M total [A] instead of billions, cooled by liquid nitrogen in dewars.
3. **"Feasible right now": no.** The planned experiments (readout at 77 K, EPR, chains) do not
   test the four things that decide this machine: ≤10⁻³ two-qubit gates in a dense dipolar
   lattice (demonstrated: fidelity 0.67–0.82 for one pair [M]), ordered NV placement at 10–20 nm,
   nanoscale crossbar readout, and electrode readout at 77 K. Each is a research programme.
   And a cryptanalysis machine is the most export-controlled thing a stealth CZ/SK company can
   build: do not make it the product; make it the capability ceiling in the defence story.

## 1. What cryptography needs, and what we have

| requirement | RSA-2048 | ECC-256 (P-256, Bitcoin/TLS) | what we have |
|---|---|---|---|
| Toffoli count | ~3–7×10⁹ (Gidney–Ekerå 2019 ~2.7×10⁹; Gidney 2025 trades qubits for more) [recalled] | ~5×10⁷ (Litinski 2023, "50 million Toffoli gates") [recalled] | irrelevant per se: time = depth × layer time |
| logical qubits (minimal designs) | ~1,400 (Gidney 2025, <1 M physical) [recalled] | ~1,000–2,300 (Roetteler et al. 2017: 2,330) [recalled] | cells are 10–50 nm apart, so 10⁴–10⁵ logical qubits fit in < 1 mm² [N] |
| reference runtime | < 1 week at 1 µs cycles, 0.1 % error (Gidney 2025) [M] | hours–day class on superconductors [recalled] | rounds 60 µs–1 ms: 60–1,000× slower per cycle |
| connectivity | one machine, or independent runs with classical post-processing | same | **no chip-to-chip quantum link above 10 K**, so only independent runs |

**The matching trick: run-tradeoffs.** Ekerå–Håstad (2017) factor RSA by a short discrete
logarithm; with tradeoff factor s the exponent per run shrinks from 1.5 n (3,072 modular
multiplications, s = 1, the Gidney–Ekerå 2019 choice) towards n/2 ≈ 1,024, and the s runs are
**independent**: each returns a few thousand classical bits, and lattice post-processing combines
them [recalled; s of order 10–30 in their analyses]. Regev (2023) goes further: ~√n ≈ 45
independent runs, each ~10× shallower than a Shor run, at the cost of ~n^1.5 qubits per run
(Ragavan–Vaikuntanathan 2024 reduce the space; Ekerå–Gärtner 2024 find the total cost not yet
better than Ekerå–Håstad) [recalled]. For superconductors these tradeoffs are a curiosity; for us
they are the architecture: **one dewar per run, a rack of dewars per key, no quantum links**.

## 2. Runtime: buying speed with qubits

Model [A]: depth-optimised arithmetic (windowed multiplication, window 5; carry-lookahead adders,
depth ≈ 4 log₂ n; modular overhead ×1.5); one logical layer = 2 d rounds; distance d from the
per-cell error p (threshold 1 %, target 10⁻¹² per layer).

| per-cell error p | d | cells per logical qubit | layer time at 60 µs rounds | at 1 ms rounds |
|---|---|---|---|---|
| 10⁻⁴ | 11 | 242 | 1.3 ms | 22 ms |
| 3×10⁻⁴ | 15 | 450 | 1.8 ms | 30 ms |
| 10⁻³ | 23 | 1,058 | 2.8 ms | 46 ms |
| 2×10⁻³ | 31 | 1,922 | 3.7 ms | 62 ms |
| 5×10⁻³ | 73 | 10,658 | 8.8 ms | 146 ms |

**Days per run** [N] (d = 15; the `.log` has d = 9 and 25):

| job | layers | rounds 60 µs | 300 µs | 1 ms |
|---|---|---|---|---|
| RSA-2048, textbook Shor (4,096 mults) | 1.9×10⁸ | 4.0 | 20 | 66 |
| RSA-2048, Ekerå–Håstad s = 1 (3,072 mults, one run) | 1.4×10⁸ | 3.0 | 15 | 50 |
| **RSA-2048, large s (~1,100 mults per run, ~20–30 chips in parallel)** | 5.1×10⁷ | **1.1** | **5.4** | **18** |
| ECC-256, Shor DLP (512 point additions) | 3.4×10⁷ | 0.7 | 3.5 | 12 |
| **ECC-256 with tradeoff (~300 point additions per run)** | 2.0×10⁷ | **0.4** | **2.1** | **6.8** |

Reading: with ~1 ms rounds (today's realistic 77 K readout plus 20 nm-pitch gates) RSA-2048 takes
~18 days per key on ~25 dewars; ECC-256 about a week. With 60 µs rounds (electrode readout 100×
better than optics, 10 nm pitch) RSA is a day and ECC-256 ten hours. **A machine that opens one
ECC-256 key per week is cryptographically relevant** for targeted, high-value keys (root CAs,
long-lived secrets, large wallets): the "harvest now, decrypt later" threat model does not need
throughput.

The slow cycle has one benefit: the 10 µs control reaction time that constrains superconducting
designs is irrelevant, and decoding can run in software.

## 3. The chip: a speck of diamond

Per chip [A]: RSA ~13,000 logical qubits (5,000 data; ~40 Toffoli factories × ~200); ECC ~6,500.

| design | cells per logical | pitch | cells | area | side | flood laser (10⁵ W/cm²) | readout data (60 µs rounds) |
|---|---|---|---|---|---|---|---|
| RSA, wire-less, p = 3×10⁻⁴ | 450 | 20 nm | 5.8×10⁶ | 0.002 mm² | 48 µm | 2.3 W | 6 GB/s |
| RSA, wire-less | 450 | 50 nm | 5.8×10⁶ | 0.015 mm² | 121 µm | 15 W | 6 GB/s |
| RSA, wired (go-plan) | ~1,000 | 50 nm | 1.3×10⁷ | 0.03 mm² | 180 µm | 33 W | 14 GB/s |
| ECC, wire-less | 450 | 20 nm | 2.9×10⁶ | 0.001 mm² | 34 µm | 1.2 W | 3 GB/s |

Consequences [N]:
- **Qubit count is not the problem.** The whole RSA machine is smaller than a hair's width.
- **Flood illumination works.** Because the area is tiny, saturating every NV takes 1–30 W of
  532 nm light, i.e. an industrial laser and 0.02–0.7 L/h of nitrogen boil-off (161 kJ/L). No
  scanning optics, no objective, no single-photon detectors: a window, a laser, and electrodes.
- **Readout bandwidth is a PCIe bus**, not a data centre: 3–14 GB/s per chip.
- The go-plan's "10–1,000 logical qubits" capacity limit (§13) was the optical readout pitch.
  Electrodes remove it.

## 4. The five "crazy" ideas, with their numbers

1. **Spin DRAM.** Read the NV lattice through a nanoscale crossbar of electrodes, like DRAM bit
   and word lines (DRAM bit-line pitch is ~40 nm, 3D-NAND word lines ~20 nm [A, industry]).
   N×N lines address N² cells; the periphery is standard CMOS, which works well at 77 K (cooled
   image sensors are routine) [A]. The single-NV photocurrent is sub-pA to pA class [recalled;
   verify against Siyushev et al., Science 363, 728 (2019)]; one shot of 60 µs then carries
   10⁴–10⁵ electrons, far above CMOS read noise, so the fight is background current and line
   capacitance, not shot noise.
2. **Stark-gate addressing ("spin transistor").** The NV ground state shifts by
   d_∥ = 0.35 Hz·cm/V along the axis [M, Dolde et al. 2011]. 1 V across 20 nm is 5×10⁵ V/cm,
   below diamond's ~10⁷ V/cm breakdown, and shifts the transition by ~175 kHz [N] (0.2 V: 35 kHz).
   At 1 T only d_∥ acts to first order (the 17 Hz·cm/V transverse term is suppressed by the
   56 GHz splitting), so forget the MHz numbers one gets at zero field. 35–175 kHz is enough to
   pull a cell out of a global drive with ≤100 kHz Rabi frequency: local gates with gate voltages,
   global microwaves. Untested as an addressing scheme [A].
3. **Surface-code rounds are translation-invariant**, so >99 % of control is global (one
   microwave sequence, one rf sequence, one laser flash per round). Only patch boundaries and
   lattice-surgery operations need local control, which is where idea 2 comes in.
4. **Independent runs as the interconnect.** Ekerå–Håstad or Regev: s dewars, no quantum links,
   a classical computer combines the results. Scale-out by buying dewars. Batch attacks (one key
   per dewar) scale the same way.
5. **Use the cells' nuclear spins.** Each NV cell already carries 1–3 nuclear memories; data
   lives there, the electron is the ancilla. That is the current design; it halves the electron
   count per logical qubit and is why flood illumination does not erase the data (the #19 leak
   budget).

## 5. Pitch: the one parameter that sets the speed

Direct NV–NV gate time 1/J [N]:

| pitch | J | one gate | four gates per round | next-nearest coupling |
|---|---|---|---|---|
| 5 nm | 416 kHz | 2.4 µs | 10 µs | J/2.8 |
| 7.5 nm | 123 kHz | 8 µs | 32 µs | J/2.8 |
| **10 nm** | 52 kHz | 19 µs | **77 µs** | J/2.8 |
| 15 nm | 15 kHz | 65 µs | 260 µs | J/2.8 |
| **20 nm** | 6.5 kHz | 154 µs | **615 µs** | J/2.8 |
| 25 nm | 3.3 kHz | 300 µs | 1.2 ms | J/2.8 |

- 60 µs rounds need ≤10 nm pitch; 20 nm gives ~0.7 ms rounds (the "1 ms" column above).
- Electrodes at 10 nm pitch are beyond any lithography; at 20–40 nm they are NAND/DRAM class.
  The way out: electrodes at 40 nm pitch, each covering a 2×2 or 4×4 block of NVs, with Stark or
  frequency addressing inside the block [A].
- The price of density: always-on dipolar coupling to every neighbour (next-nearest at J/2.8,
  second at J/8). This is the NMR-crystal control problem. The coherence-limited gate error
  (3×10⁻⁵–5×10⁻⁴ at 77 K) is the floor; the measured pair fidelity is 0.67 (Dolde 2013) and 0.82
  (2014) [M], i.e. errors of 0.2–0.3, two orders of magnitude above threshold. This gap, not
  coherence, decides the machine.

## 6. Bill of materials, as cheap as it gets (orders of magnitude, all [A])

| item | choice | why cheap | cost class |
|---|---|---|---|
| cooling | LN₂ dewar per chip (not even a cryocooler) | 161 kJ/L, €0.1–0.5/L; watts of heat are free | €5–50 k per dewar |
| magnet | 1 T SmCo Halbach (NdFeB loses remanence below ~135 K) | permanent, no power, no 4 K | €10–30 k |
| diamond | ¹²C CVD plate, δ-doped N layer, mm² | only mm² are needed | €10–50 k incl. implantation |
| electrodes | e-beam crossbar at 20–40 nm over < 0.1 mm² | university cleanroom (e.g. CEITEC Brno) | €50–300 k per iteration |
| light | 1–30 W 532 nm flood, one window | no optics, no detectors | €10–50 k |
| microwaves | global 25–31 GHz (NV at 1 T) + 4–11 MHz rf; a few channels | translation-invariant code | €50–150 k |
| readout CMOS | sense-amplifier ASIC at 77 K (MPW run) or FPGA + ADCs | standard CMOS works at 77 K | €100–500 k |
| decoders | GPU/FPGA rack; slow rounds allow software decoding | 60–1,000× more time per round than superconductors | €0.3–3 M |
| **demonstrator** (10⁴–10⁵ cells, logical memory) | | | **€1–3 M** |
| **crypto-scale** (25 dewars × 10⁷ cells, fab iterations, team, 5–8 years) | | | **€30–100 M** |

Superconducting CRQC estimates sit at ~10⁶ physical qubits across hundreds of dilution
refrigerators [A, industry roadmaps]: billions. Our number holds only if section 7 holds.

## 7. What the experiments do not cover (the real "feasible" test)

| unproven step | status | why it decides everything |
|---|---|---|
| two-qubit gate error ≤ 10⁻³ in a dense always-on dipolar lattice | pair fidelity 0.67–0.82 [M]; no array result | at 5×10⁻³ the overhead is 10,658 cells per logical qubit and layers 5× slower (section 2): the machine dies |
| ordered NV placement at 10–20 nm with high yield | implantation yield ~1–50 %, positioning ~10 nm [A]; no ordered 20 nm array shown | missing cells force adaptive codes with lower thresholds and slower routing |
| nanoscale crossbar photocurrent readout | single-NV photocurrent shown with a focused laser and macroscopic contacts [M]; no crossbar, no nm pitch | sets readout time and hence the round |
| electrode readout at 77 K | all demonstrations found are at room temperature | the whole design point |

Also unproven at this scale: Stark-gate addressing (idea 2), charge stability of 10⁷ NVs under
flood light and bias, and the ¹³C-memory leak budget under flood illumination every round.

## 8. Second opinion

| dimension | confidence | reason |
|---|---|---|
| technical rigour | Medium-Low | the depth model is first-order (window 5, carry-lookahead, 2 d rounds per layer, ×1.5 modular overhead); the Toffoli-factory count is a rough fit; several literature numbers are recalled, not re-read; the gate-fidelity gap is ×100 |
| business viability | Low–Medium | the cost story is strong *if* the physics works, but "cryptanalysis" shrinks the investor pool and invites state control; 5–8 years before any key is opened |
| risk / blind spots | Medium | export control and dual-use are flagged; the pitch–electrode tension and the always-on coupling are named; the biggest blind spot is yield at 10⁷ cells |

Three challenges:
1. **The gap between 0.82 and 0.999 for an NV–NV gate** has stood for a decade. No experiment
   in our plan attacks it. This should be the first new experiment if cryptography is the goal.
2. **The s-run tradeoffs are quoted from memory.** Before any external use, re-derive the per-run
   operation counts from Ekerå–Håstad 2017 and Ekerå 2020/2021.
3. **Export control.** Quantum computers above set qubit and error thresholds are on the EU
   dual-use list (Regulation 2021/821, 2024 update) [recalled; verify thresholds]; a declared
   cryptanalysis purpose is the most sensitive case. Any public claim changes the company's
   regulatory status. Keep it internal and in government conversations.

## 9. Decisions, lean path, fundraising

- **Do not make cryptanalysis the product.** [Hard to Reverse: public positioning and export
  status] Use it internally as the capability ceiling: "the same chip that stores a logical qubit
  at 77 K is, with 25 dewars, a CRQC for €30–100 M".
- **Add one experiment to the go-plan: a two-NV gate at ≤ 20 nm with error ≤ 10⁻²**, then
  ≤ 10⁻³. It costs the same as the readout experiment and decides whether dense wire-less cells
  are real. [Reversible]
- **Lean path (weeks, ~€0):** re-derive the Ekerå–Håstad / Regev per-run counts; ask the
  Nesládek group the electrode questions (77 K, pitch, shot time); write a one-page "capability
  ceiling" memo for defence funders (NATO DIANA, EDF, national MoD) without public claims.
- **Fundraising lens.** Strengthens: a credible, cheap CRQC story is the strongest possible
  defence-funding narrative, and "dense + independent runs" is a genuine architectural match no
  superconducting team can copy. Complicates: dual-use ownership and investor restrictions;
  five unproven steps; the pitch is only honest if the 0.82 → 0.999 gate gap is stated up front.

## 10. If every experiment passes: can we build many small machines and run RSA? (added 2026-10-25)

**Yes in principle, and "many small machines" is the right shape**, with three qualifications:
what "every experiment" must include, what is still engineering after the experiments, and who may
legally run it.

**"Small" means physically small, not logically small.** One Ekerå–Håstad run cannot be split
across machines, so every unit must be a complete fault-tolerant computer of ~13,000 logical
qubits (~6×10⁶ cells, a ~50–120 µm region of diamond). Because the runs are independent, the
~25 regions can even sit on one chip (25 × 0.002 mm² = 0.05 mm²; ~60 W of flood light,
~150 GB/s of readout [N]); a few chips in a few dewars is the sensible compromise against
single-point failure.

**What "all experiments pass" has to include** (the first four are the go-plan bets and the four
of section 7; the last three are usually forgotten):

| # | experiment | pass criterion |
|---|---|---|
| 1 | NV ¹⁵N/¹³C-memory readout at 77 K | ≥ 99.2 % (bet B1) |
| 2 | electrode readout at 77 K, single NV | fidelity ≥ 0.99, shot ≤ 60–300 µs |
| 3 | two NVs ≤ 20 nm apart read separately by electrodes | yes/no |
| 4 | two-NV gate at ≤ 20 nm | error ≤ 10⁻³ |
| 5 | **a lattice, not a pair**: 3×3 to 5×5 NVs with always-on couplings, gates still ≤ 10⁻³ | the pair result does not imply this |
| 6 | **coherence of NVs 20–40 nm below electrodes** | T₂ ≥ 10 ms with decoupling; shallow NVs today show 10–200 µs (surface noise) [A, literature range]; this is the hidden physics risk of electrode readout |
| 7 | **ordered placement**: a 20 nm-pitch array with ≥ 90–95 % working cells | the surface code tolerates ~5–10 % missing qubits with super-stabilisers at a reduced threshold [recalled: Auger et al. 2017; Nagayama et al. 2017] |

**What remains after all seven pass (engineering, 5–8 years, no new physics):**
- **Yield and redundancy at 10⁷ cells**: crossbar lines without opens or shorts (DRAM solves this
  with spare lines and repair maps); cell-level yield ≥ 90–95 %.
- **Cells are not identical.** Each NV's ¹³C memory has a random coupling, so the "one global
  sequence for every cell" picture holds for the electron gates but not for the memory gates.
  Either select cells whose coupling falls in a narrow band (costs yield) or drive memories
  locally with Stark gating plus per-cell calibration tables, as image sensors calibrate 10⁷
  pixels. Engineering, but it is the largest control-software job in the project.
- **Crosstalk management** in the dense lattice: decoupling sequences for next-nearest (J/2.8)
  and second (J/8) neighbours, verified at scale.
- **Factories, lattice surgery, decoding**: standard; slow rounds make decoding easy.
- **Fab generations**: a 10⁴-cell logical memory (years 1–3), 10⁵–10⁶ cells with factories
  (years 3–5), 10⁷ cells × 5–25 units (years 5–8).

**Time and cost in the all-pass world** [A]: €30–100 M and 5–8 years to the first RSA-2048 key
(1–18 days per key depending on the round time, section 2). That arrives around when the leaders
plan 10⁶-qubit machines (industry roadmaps ~2029–2030+), but at a few percent of their cost per
machine and without helium. The honest competitive position: not first, but the cheapest and most
deployable, which is exactly why it is a proliferation problem.

**Who may run it.** Factoring keys you do not own is a crime (unauthorised access, CZ and EU
law); the only legal operators of such a machine are states and their contractors, and the only
legal company role is to build or demonstrate it under contract, or to run it on test keys and on
PQC-migration benchmarks. Combined with export control (section 8), this means: the "many small
machines" plan is a government programme, not a startup product. [Hard to Reverse]

**Lean path:** the same as section 9, plus a 3×3 lattice gate experiment (item 5) and a
shallow-NV-under-electrode coherence measurement (item 6) in the first experimental year; both
are cheap relative to what they decide.

Confidence: Medium that all-pass implies buildable in 5–8 years for €30–100 M; Low that all
seven pass (items 4–6 have no precedent).

## 11. Compressing the schedule (added 2026-10-25, user: "we don't have 5–8 years")

The 5–8 years of section 10 was a sequential, conservatively funded schedule. It compresses to
**~36 months best case, 42–48 with one surprise**, by doing three things: let AI take every
thinking-bound task, buy the hands-bound work from partners in parallel, and run the stages
speculatively (build stage n+1 while stage n is still unproven). Cost rises to €60–150 M [A],
front-loaded, because speculative builds get written off when a bet dies.

**What compresses and what does not.**

| kind of work | examples | lever | compression |
|---|---|---|---|
| thinking-bound | electrode geometry and Stark-gating design, decoupling sequences for the lattice, control stack, calibration pipelines for 10⁷ cells, decoders, data analysis, literature, paperwork | frontier AI models, whichever we get access to | ×5–10 |
| hands-bound | running experiments, fab process development, assembly of units | 3–5 partner labs in parallel; commercial implantation; FPGA before ASIC | ×2–3 |
| physics- and logistics-bound (floors) | ¹²C diamond growth and supplier queue (2–4 months; mitigate with three suppliers and stock plates); implantation turnaround (2–6 weeks); e-beam process cycles at 20–40 nm (2–3 weeks each, several needed); foundry ASIC shuttles (2–3 month cadence, 6–9 months design-to-chip); yield learning (each fab generation 2–3 months, ~4–6 generations from 10³ to 10⁷ cells); hiring the first ten people (3–6 months); raising the first €20 M (3–9 months) | parallel variants per fab generation cut the number of generations, not their length | ×1–1.5 |

Two floors are in our favour: a liquid-nitrogen cooldown takes hours, not the days of a dilution
refrigerator, so our experimental loop is already the fastest in the field; and a gate-fidelity
benchmark to 10⁻³ needs 10⁴–10⁶ shots, i.e. hours, not weeks.

**Compressed critical path (all tracks start at month 0):**

| months | track A: physics | track B: fabrication | track C: control and software (AI-heavy) | track D: company |
|---|---|---|---|---|
| 0–3 | partner labs signed (electrode readout, NV pairs, shallow NVs); material ordered from three suppliers | e-beam crossbar process development starts speculatively | FPGA control stack, calibration database, decoder; simulated designs for electrodes, Stark gating, lattice decoupling | first €20–40 M; export-control counsel; government counterpart |
| 3–9 | experiments 1, 2, 3, 4 and 6 in parallel at three labs | ordered placement process v1 (item 7); crossbar v1 at 10³ cells | control stack on partner hardware | hire the core 10–15 |
| 9–15 | lattice experiment (item 5), 3×3 then 5×5 | crossbar at 10⁴ cells | first logical memory, d = 3, attempted by month 15–18 | kill or double down on each bet |
| 15–27 | gates at 10⁻³ in the lattice | 10⁵–10⁶ cells; two ASIC shuttles | factories, lattice surgery, software decoding at scale | second raise or government contract |
| 27–36 | – | 10⁷-cell chips, five units | first RSA-2048 run (1–18 days per key, section 2) | – |

**The Altman rules that apply, and the one that does not.**
1. Assume success and build the next stage now; accept the write-off. [Reversible per stage]
2. Run the branches as parallel bets with dated kill criteria: wired vs wire-less; electrode vs
   Stark addressing; 10 vs 20 nm pitch.
3. Buy, don't build: partner labs, commercial implantation, FPGAs, foundry shuttles.
4. Give AI every task that is thinking-bound, which is about half the work.
5. **The exception: do not rush the truth.** A false positive in items 4–6 (gate fidelity,
   lattice, surface noise) costs 6–12 months regardless of AI, and is the way to lose the two
   years we are trying to save. One physics team owns the pass/fail statistics and is not on the
   speculative clock.

**What the turbulence also means.** Funding windows and export rules can change inside a
36-month programme; a government counterpart from month 0 (section 10) is the hedge, not a
formality.

Confidence: Medium that 36–48 months is reachable if all seven experiments pass by month 15; the
schedule risk is a physics surprise, not thinking speed.

## Sources

- Gidney, "How to factor 2048 bit RSA integers with less than a million noisy qubits", arXiv:2505.15917 (2025).
- Gidney & Ekerå, Quantum 5, 433 (2021), arXiv:1905.09749.
- Ekerå & Håstad, PQCrypto 2017; Ekerå, Des. Codes Cryptogr. (2020); Ekerå, J. Math. Cryptol. (2021).
- Regev, arXiv:2308.06572 (2023); Ragavan & Vaikuntanathan, arXiv:2310.00899 (2024); Ekerå & Gärtner, arXiv:2311.05545 (2024).
- Litinski, arXiv:2306.08585 (2023); Roetteler, Naehrig, Svore & Lauter, ASIACRYPT 2017.
- Dolde et al., Nat. Phys. 7, 459 (2011) (Stark coefficients); Dolde et al., Nat. Phys. 9, 139 (2013); Dolde et al., Nat. Commun. 5, 3371 (2014).
- Siyushev et al., Science 363, 728 (2019); Carmans, Petrov & Nesládek, arXiv:2603.16502.
- Draper, Kutin, Rains & Svore, "A logarithmic-depth quantum carry-lookahead adder", arXiv:quant-ph/0406142 (2004).
- Nickerson, Li & Benjamin, Nat. Commun. 4, 1756 (2013); go-plan and alternatives report (this project).
