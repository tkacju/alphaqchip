# Deliverable G: decision

Date: 2026-10-12. Decision labels follow the project convention: [Reversible] or
[Hard to Reverse].

## Answer to the program's question

The simplest experimentally achievable architecture with progressively better logical
performance and a credible path to fault tolerance is **nuclear-memory islands of deuterated
N@C60-C9H8O at 5-10 K, read through one shallow NV per ancilla**. It is the only family with
any feasible design.

**The result is a projection, not an achievement.**
- **Projected Lambda:** 2.4-2.7 for the baseline (Stim) and about 3.0 for the simplest variant
  (discovery engine, P10 2.0). The best design found reaches 3.7.
- **It rests on nine unmeasured hypotheses.**
- **It rests on one open design problem:** crosstalk isolation of parked molecules in 2D.

**No architecture is feasible at 20-300 K with the measured physics.** The binding limits are:
- the product of readout time and electron T1;
- the measured loss of the N@C60 signal at 300 K under the NV laser.

So the 300 K and 250 K logical-qubit tracks are closed. This holds for this molecule class and
every readout route in the evidence base.

## The five questions

### 1. Strongest near-term experiment

M1 (spin counting, HPLC purification, m_I-resolved T2) run in parallel with M4a (ensemble ENDOR
of the nitrogen at 5-20 K):
- **about EUR 40-80k and 3 months;**
- **M1 decides** the coherence mechanism, and with it the chemistry route.
- **M4a decides** nitrogen storage, the linchpin: Lambda moves from 1.07 without storage to
  2.4-3.4 with it.

[Reversible]

### 2. Strongest architecture

Nuclear-memory islands, B2 in `B_architectures.md`. The recommended baseline is the
simplest-and-cheapest front design:
- deuterated derivative at about 4.3 nm;
- prepared 14N m_I 0/+1 classes;
- resonant NV readout with a majority of five;
- 14N storage with a 6 mT RF swap at about 0.08 T;
- no gradient magnets.

[Hard to Reverse once fabrication starts; Reversible until M4b]

### 3. Highest-upside hypothesis

- **Physics:** a molecular 14N T2n >= 100 ms at 5 K. It is the single number that most changes
  the outlook (Stim: Lambda 1.9 at 17 ms, 2.4-2.7 at 100 ms, 3.4 with the other levers). It is
  also cheap to test (M4a).
- **Materials:** the fast bath being removable byproducts. It is cheap to test (M1). If true,
  purification plus deuteration lifts the room-temperature Hahn T2 from 7.6 us to 12-25 us
  (purified) and further with deuteration. That transforms the sensing value of the material
  even though it does not reopen room-temperature QEC.

### 4. What to abandon

[Hard to Reverse: stop spending here]

- room-temperature and 250 K logical-qubit work with N@C60 electron qubits;
- laser-based NV readout of N@C60 at 300 K;
- dense frequency-addressed S = 3/2 arrays;
- global decoupling for S = 3/2;
- echo CZ at the class-limited Rabi frequency;
- the NV as the QEC ancilla at 93 % readout;
- dipolar links between islands;
- R4 as a device design;
- the "15-20 us" target as a design goal.

### 5. Evidence needed before fabrication

All must be met before committing to a 2D island device:

| # | evidence | threshold | experiment |
|---|---|---|---|
| 1 | molecular 14N T2n at 5 K | >= 17 ms (go), >= 100 ms (margin) | M4a |
| 2 | electron T2 at 5 K, deuterated (+ purified) | CPMG >= 1 ms; quasi-static rms <= 13 kHz, or a correlation time >= 10x the round | M1, M3 |
| 3 | single-shot NV-DEER readout of one molecule | >= 99.5 % in <= 300 us; >= 1e5 readouts survived | M4b |
| 4 | electron-nitrogen swap | <= 3e-3 at an RF field compatible with 5 K heat load | M4a, then single molecule |
| 5 | 15N-labelled derivative or 14N m_I preparation | A(15N) measured (prediction 22.25 MHz); preparation >= 99 % | synthesis, M4a |
| 6 | placement and orientation | positional sigma <= 0.5 nm at 4-4.5 nm; orientation spread <= 10 degrees | M2, fabrication partner |
| 7 | 2D crosstalk isolation | a simulated scheme with <= 1e-4 per pair per round (S1 alone is marginal) | next simulation step (C, section 4) |
| 8 | a link beyond one island | a QEC-grade interconnect; none exists in the evidence base | open |

## Competitive check (second-opinion item)

NV-13C registers already ran a fault-tolerant logical-qubit protocol at cryogenic temperature
[M] (Abobeih et al., Nature 606, 884 (2022): the 5-qubit code with flags on 7 qubits; logical
error not yet below physical). A molecular architecture at 5-10 K competes directly with that
platform. The case for it must rest on three things:
- chemistry-defined, deterministic registers;
- MHz electron-electron gates;
- more qubits per NV.

Each must be demonstrated (M5) before investors are told it is an advantage.

## What would change this decision

- **A sub-microsecond single-molecule readout at room temperature** (no route known) would
  reopen the 300 K track. The same holds for a molecule with T1e >= 100 ms at 300 K, which is
  outside this molecule class.
- **M4a giving T2n < 17 ms** removes the only feasible architecture. The program would then fall
  back to sensing and diagnostics.
- **M1 showing that coherence is intrinsic** (purified T2 <= 9 us) removes the chemistry lever.
  The 5 K deuterated numbers would then rest on the CCE 2H bath alone and need M3 confirmation.
