# Deliverable C: the 2D-addressing problem, quantitatively

Tags: [M] measured, [T] transfer, [C] computed here, [A] assumption, [H] hypothesis.

## 1. The model (what is and is not included)

| ingredient | how it enters | where |
|---|---|---|
| dipolar interactions, full angular dependence | J = 52.04 MHz nm^3 (1 - 3 cos^2) / r^3; the field normal to the film, or along the bond | `dipolar.py` |
| crowding | interaction graph above the per-round tolerance; DSATUR colouring plus a hexagonal-packing bound K >= (sqrt3/2)(R/a)^2 | `addressing.py` |
| per-round tolerance | sum over same-class partners of (pi J t_round)^2 <= 1e-3; halved for S = 3/2 (the flip-flop is twice the Z Z) | `addressing.py` |
| global vs local control | multi-tone pulses on one shared line; slot >= kappa Omega + 6 sigma_line (kappa = 10) | `addressing.py`, `highfid.py` |
| bandwidth and selectivity | exact S = 3/2 central pulse; class-limited Rabi = gap / 10 | `addressing.py`, `highfid.py` |
| crosstalk and leakage | exact 16-level pair: flip-flops between classes, satellite leakage | `highfid.py` |
| decoherence | T2_dd for gates and idling; the quasi-static bath separately (OU fits) | `designs.py`, `highfid.py` |
| correlated and long-range errors | residual Z Z on neighbouring data pairs, in Stim | `qec_sim.py` |
| disorder | positional sigma 0.25 and 0.5 nm (Monte Carlo) | `search.py` |
| gradients, wiring, heat, fabrication | planning tables only: complexity, months, kEUR. RF of 6-17 mT at 5 K is flagged as a heat-load risk, not simulated | `search.py` |

## 2. The four solution families

### 2.1 Frequency engineering (minimum spectral classes)

**Class counts for dense arrays** (S = 3/2, 5 K, deuterated, resonant readout round of about
0.3 ms, Rabi 10 MHz) [C] `stage1_rows.json.gz`:

| pitch (nm) | classes K | spectral span |
|---|---|---|
| 3 | 3998 | 450 GHz |
| 5 | 1455 | 149 GHz |
| 10 | 397 | 40 GHz |
| 20 | 156 | 15.6 GHz |
| 30 | 122 | 12.2 GHz |

Even with an ideal 1 us readout, 260-310 classes are needed. The tolerance is set by the round
time: a long readout round makes every distant same-class pair count.

**Class sources available to the N@C60 central transition** [C] `stage2.md`:

| source | classes | gap to the nearest other line | max selective Rabi (kappa = 10) |
|---|---|---|---|
| 14N, all manifolds | 1 clean (m_I = 0) + 2 crowded | 15.86 MHz (m_I = 0); 2.62 MHz (m_I = +-1, next to the other manifold's satellite) | 1.59 / 0.26 MHz |
| 14N, only m_I 0/+1 present (prepared) | 2 | 15.86 MHz (14N m_I 0/+1 lines); 18.4 MHz to satellites | about 1.6 MHz |
| 15N [T] | 2 | 12.09 MHz | 1.21 MHz |
| 14N(m_I = 0) + 15N, mixed | 3 | 11.12 MHz | 1.11 MHz |
| orientation (D') | 0 for central lines (first order) | moves satellites only | n/a |
| g anisotropy | 0 (g isotropic, 2.0016) | n/a | n/a |
| nanomagnet gradient [H] | 1D, about 5.6 MHz per nm per (0.2 mT/nm) | grows with pitch | up to a few MHz |

**Verdict.** At most 2-3 natural classes, 11-18 MHz apart. That is enough for an island, or a
bipartite nearest-neighbour lattice with parked next neighbours, and nowhere near a dense
array.

### 2.2 Hamiltonian engineering (WAHUHA, MREV, selective recoupling)

[C] `decoupling.py`, `stage1.json` family E:

- **Spin-1/2 pair:** cancelled exactly by WAHUHA. Three or more spins leave a second-order
  residual of about 1e-3 at T Tc = 0.1 (MREV-8).
- **S = 3/2 central transition:** the isotropic part -(T/4) s.s survives every collective
  sequence; the residual is about 0.5-0.6. **Abandon** decoupling for S = 3/2.
- **Inter-class Z Z** under a synchronised cycle is scaled to 1/3, so CZ slows 3x.
- **Hardware requirement:** Rabi >= 33-100 x the largest coupling (Magnus convergence plus
  finite pulses). That is 509 MHz at 1.5 nm, 64 MHz at 3 nm and 14 MHz at 5 nm.
- **With a realistic round** (0.3 ms readout), even spin-1/2 plus decoupling needs 101
  classes, because the tolerance is per round.
- **Verdict.** Keep only for spin-1/2 molecules, and only if their readout is fast (<= 10 us).

### 2.3 Optimal control (GRAPE; controllability first)

[C] `grape.py`, `stage2.md` section 6:

- **Controllability test:** dimension of the dynamical Lie algebra for three spins under one
  global field.
  - Symmetric cluster (two ends share a class): **38 of 63**. Uncontrollable, and GRAPE stalls
    at a CZ infidelity of 0.27.
  - Fully distinct classes: **63 of 63**, and GRAPE reaches CZ 2.0e-4. The exact gradient
    check gives 2.4e-10.
  - **Rule:** optimal control cannot repair a symmetry. Coupled clusters must have distinct
    classes.
- **S = 3/2 pairs** (exact 16-level simulation):
  - The free-evolution CZ, with virtual Z and the time calibrated, beats every echo variant
    (echo 9-20 % at the class-limited Rabi).
  - Coherent error, field normal to the plane: 1.2e-2 at 3 nm, 2.8e-3 at 3.5 nm, 1.5e-3 at
    4 nm, 4.6e-4 at 5 nm, 3e-4 at 6 nm.
  - The quasi-static bath adds 0.40 (2 pi sigma t_CZ)^2. At the 5 K deuterated bath (12.6 kHz)
    the total is 2.3e-3 at 4 nm, 3.9e-3 at 5 nm and 1.0e-2 at 6 nm. Shorter gates win; the
    optimum is about 4 nm.
- **Not done:** robust (detuning-ensemble) GRAPE for S = 3/2 pairs. The spin-1/2 code supports
  ensembles; S = 3/2 needs a 16-level extension. Expected gain: the quasi-static term, which
  is about half the 4 nm budget.

### 2.4 Topology change

[C] `stage1.json` families B/C, `stage2.md`, `stage3.md`:

| topology | result |
|---|---|
| islands of 3-5 molecules, one hub NV | the only feasible family; needs nitrogen storage, which turns Lambda 1.07 into 2.4-3.4 |
| one NV per ancilla in a 2D code | what the Stage-3 surface-code numbers assume |
| magic-angle placement against back-action | not reliable in 2D (several NVs); rejected by a worst-case rule |
| dipolar links between islands at 10-25 nm | 0.9 % at 10 nm (5 K deuterated) to over 10 %: no modular scaling |
| 1D chains (phase-flip repetition code) | dephasing suppressed about 6x from d = 3 to 5, then a floor of d x 3e-4 from electron T1 flips during storage; a demonstrator, not a memory |

## 3. Which assumptions to keep and which to abandon

- **Abandon:**
  - dense, uniformly addressed S = 3/2 arrays;
  - decoupling for S = 3/2;
  - echo CZ at the class-limited Rabi frequency;
  - magic-angle tricks;
  - native dipolar links.
- **Keep:**
  - islands with nitrogen storage;
  - 2-3 isotope or m_I classes;
  - a free-evolution CZ at about 4 nm with virtual Z and frequency tracking;
  - GRAPE only for clusters whose classes are all distinct;
  - one NV per ancilla.

## 4. The open problem: crosstalk isolation of parked molecules (F8)

**Why it is open.** Nitrogen storage parks the data of idle molecules. Their electrons then sit
in eigenstates: no dephasing, and no electron Z Z on the stored data. Two couplings remain:
1. **Class-selective microwave pulses** also act on parked molecules of the same class, whose
   nitrogen holds data in a superposition.
2. **Shelving the parked electron in |+3/2> or |-3/2>** keeps it off the qubit drive, but opens
   a resonant flip-flop with an active same-class neighbour. The flip-flop amplitude is 0.75 J,
   because the |3/2> <-> |1/2> transition is shared.

**Candidate schemes** (to simulate next; none simulated yet):
- **S1, time-multiplexed activation.** Only molecules of the same class farther apart than the
  tolerance radius are active at once.
  - For S = 3/2 with a 5 us active window and a 1e-3 budget, J_tol = 356 Hz, so the
    radius is R = 53 nm [C].
  - At 4.3 nm pitch that means about 130 sub-layers per gate layer, and about
    0.8 ms of gates per round, while everything else is stored.
  - Storage then costs about 0.23 % per round from electron T1 alone at
    5 K, before any nitrogen T2 limit.
  - **Verdict.** S1 alone is marginal: it consumes most of the Lambda margin.
  - **Weakness:** it also does not stop microwave pulses from touching parked same-class
    molecules.
- **S2, a three-level nitrogen encoding.** The data live in two 14N levels; the third level
  marks "active".
  - Microwave pulses are tuned to the active manifold's central line.
  - **Weakness:** that line is the crowded m_I = +-1 line (2.6 MHz gap), unless the active
    manifold is m_I = 0 and data use +-1.
- **S3, gradient-assisted classes.** A nanomagnet gradient gives more than five local classes,
  so parked same-class molecules are always far away.

**Decision.** S1 + S2 is the cheapest to evaluate (a 4-6-molecule exact simulation of storage,
activation and the shared microwave line). Until it is done, every 2D Lambda in this program is
conditional on crosstalk of <= 1e-4 per pair per round (Lambda 2.4-2.7). The value falls to
2.05 at 1e-3.
