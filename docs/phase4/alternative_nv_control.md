# An independent audit of the room-temperature NV control no-go (Phase IV, Task 2)

Date: 2026-10-13.

**Code:** `alphaqchip.phase4.nv_control`, `alphaqchip.phase4.nv_register`.

**Script:** `scripts/phase4_nv_control.py`.

**Data:**
- `docs/phase4/data/nv_control_part1.json` (axis mismatch, CNOT constructions);
- `nv_control_part2_part3_part4.json` (controllability, interaction bounds, azimuth Z_L);
- `nv_control_part5.json` (optimal control).

**Tags:** [V] measured, [D] derived, [N] numerical (this phase), [A] assumption, [—] missing.

## 1. The three claims, separated

| claim | Phase IV status | basis |
|---|---|---|
| 1. No viable operation with Phase III's DD-CROT + RF-UROT sequences | **Established, and stronger than Phase III stated** | The construction is coherently wrong for every symmetric pair (§2) |
| 2. No viable operation within the experimentally supported control Hamiltonian (bounded MW and RF, 14N, any pulse shape) at 300 K | **Established, for all 257 symmetric orbits in the data window** | An interaction-cost lower bound valid for any local control (§4), combined with the measured T1(T) [V] |
| 3. No viable operation under any conceivable architecture | **Not established; not claimed** | Architectures outside the model are open (§7) |

## 2. The axis mismatch: Phase III's CNOT is coherently wrong

**Mechanism.** The two members of a C3v pair have equal |A_zz| and |A_perp|, but their
transverse-hyperfine azimuths differ by dphi:
- 120 degrees for C3-related members;
- a site-dependent angle for mirror-related members.

A DD block rotates each member about an axis set by its own azimuth. The exact DD unitaries
confirm that the conditional angles are identical and the axes differ by exactly dphi [N]. A
common-axis RF pulse cannot complete a controlled-X_L for both members at once.
`design_pair_crot` worked with |A_perp| only, and no error term covered this.

**Process fidelity** on {electron} x {code space}, ideal pulses, no T1. The best case is shown:
RF axis, sign, order and frame wait optimised [N, `nv_control_part1.json`].

| orbit | A_zz / A_perp (kHz) | dphi | Phase III CNOT error reported | Phase III construction fidelity | DD-only CNOT fidelity | DD-only duration |
|---|---|---|---|---|---|---|
| 1478 | 6.0 / 10.9 | -120 | 0.108 | **0.321** | **0.9997** | 1133 us |
| 1419 | 7.2 / 5.0 | 46.8 | 0.140 | 0.845 | 0.974 | 1446 us |
| 904 | 5.2 / 7.9 | 87.8 (mirror) | 0.224 | 0.573 | 0.960 | 2540 us |
| 491 | 9.9 / 14.0 | 120 | 0.142 | 0.336 | 0.991 | 1548 us |
| 1864 | -13.7 / 65.9 | 46.8 | 0.044 | 0.845 | 0.9998 | 238 us |

All values are at 0.5 T; the 1 T rows are in the JSON.

**The DD-only CNOT** (the correction found here):
1. one DD block with the electron parked in 0, an unconditional rotation of each member
   about its own axis;
2. a calibrated free-precession wait, which realigns the common nuclear frame;
3. the electron pi/2;
4. the same block with the electron in superposition.

This is the correct syndrome-extraction map when the electron starts in 0, which is how a
stabiliser measurement starts. It is not a gate on arbitrary electron inputs. Its fidelity is
limited by Phase III's CROT angle design (re-optimising it for the composite is open), and it
takes twice the CROT time.

## 3. Controllability

**Commutant test.** The dimension of {X : [X, G_k] = 0} is a robust symmetry test: a trivial
commutant (dimension 1) is necessary for full controllability. The incremental Lie closure is
reported only where the commutant corroborates it. It was shown to admit numerical-noise
directions when generators differ by ~1e-6 in scale.

| system | controls | commutant dimension | meaning |
|---|---|---|---|
| electron {0, -1} x true pair (1478, 904, 1419) | MW (x, y) + RF | **1** | no conserved symmetry; Lie closure = su(8); Z_L reachable |
| same | MW only | 2 | one conserved quantity |
| same | RF only | 3 | electron populations conserved |
| electron x hyperfine-equalised pair | MW + RF | **2** | exchange symmetry conserved: Z_L unreachable |
| electron {0, -1, +1} x 14N x pair (36-dim) | MW on both transitions + RF on 13C and 14N | 1 | no conserved symmetry |

**What breaks the exchange symmetry** that Phase III assumed protects Z_L from control:
- the azimuth difference of the transverse hyperfine;
- not a difference in A_zz.

Z_L control and the DFS protection (equal A_zz) coexist.

## 4. Interaction-cost lower bound, valid for any local control

**Statement [D].** The electron-pair coupling is S_z (x) M with
M = sum_j A_zz I_z^j + A_perp n_j . I_j_perp:
- spec(M) = {A_eff, 0, 0, -A_eff}, with A_eff = sqrt(A_zz^2 + A_perp^2);
- with arbitrarily fast control of the electron and of the pair as a whole (a strictly larger
  set than MW, RF and DD), the branch-relative pair unitary is exp(i t M_eff);
- M_eff lies in the convex hull of the unitary orbit of M, so its spectrum is majorized by
  t spec(M) (Schur-Horn);
- a controlled-X_L or controlled-Z_L needs eigenphases {pi, 0, 0, -pi};
- hence **t >= 1 / (2 A_eff)** for the single-quantum electron qubit {0, -1}, and
  **t >= 1 / (4 A_eff)** for the double-quantum qubit {-1, +1}.

Site 1478 gives 40.2 us (SQ) and 20.1 us (DQ).

**T1 floor per entangling gate.** With the electron in superposition, using Phase III's
validated event model and T1(T) from the Cambria fit [V], and a per-gate budget of 2.5e-4
(four gates per round may cost at most the matched memory over a Phase III round)
[N, `nv_control_part2_part3_part4.json`]:

| T | T1 | orbits with a gate floor <= budget (SQ / DQ) | orbits also with readout leakage <= budget (0.5 T, 200 repetitions) |
|---|---|---|---|
| 300 K | 5.4 ms | **0 / 0** | 0 |
| 200 K | 28 ms | 11 / 53 | 0 |
| 150 K | 0.11 s | 161 / 241 | 0 |
| <= 120 K | >= 0.41 s | 257 / 257 | 0 (the best leakage, 2.75e-4, is just above the budget at 0.5 T) |

**Readings:**
- **At 300 K the gate alone excludes every symmetric pair in the window,** for any control
  that uses the hyperfine interaction, including control faster than any hardware.
- **Below ~120 K the gate stops binding and readout leakage binds.** At 1 T (4x less leakage)
  the budget is met.

**Smallest single changes that would flip the 300 K result** (best site, gate at the bound):
- **T1 x 8.9 (SQ) or x 5.3 (DQ),** i.e. T1 ~ 28-48 ms, about 180-200 K by the Cambria fit;
- **and** 2.3x less readout leakage (field x 1.5).

These are necessary, not sufficient: real gates sit 10-50x above the bound (§6).

## 5. Z_L without dA: the azimuth mechanism

**Mechanism [D, N].** A parked-electron DD pi rotation acts on the code space as X_L(dphi); an
RF pi acts as X_L(0). Their product is Z_L(2 dphi).

**Controlled version.** Two DD-only CNOTs interleaved with RF pi pulses give
controlled-Z_L(4 dphi) [N]:

| orbit | dphi | 4 dphi (mod 360) | controlled phase found | code-space leakage | duration |
|---|---|---|---|---|---|
| 1419 | 46.8 | 187.3 | 187.5 (a CZ_L to 7.5 degrees) | 6.1 % (from the DD-only CNOT's 0.974) | 3.9 ms |
| 904 | 87.8 | 351.2 | 357.7 | 7.8 % | 6.1 ms |
| 1478 | -120 | 240 | 240.1 | 0.1 % | 3.3 ms |

**CZ_L needs dphi ~ 45 + k x 90 degrees** (mirror pairs). This answers Phase III's "[[5,1,3]]
needs a new Z_L mechanism": the mechanism exists. It does not rescue [[5,1,3]]: each CZ_L costs
two CNOTs (>= 2 x 1.1 ms with DD-only gates).

## 6. Two independent optimal-control solvers

**Problem:** the syndrome-extraction map of site 1478 at 0.5 T (electron starting in 0).

**Bounds:** MW Rabi <= 20 MHz, RF Rabi <= 20 kHz, 5 ns steps. No spectator constraint (an
optimistic restriction).

**Solvers:**
- **GRAPE:** exact gradients through each step's eigendecomposition (checked against finite
  differences), L-BFGS-B. Seeded with a first-order CPMG train sized to T, or random.
- **CRAB:** a randomised Fourier basis near the Larmor frequency, Nelder-Mead. A different
  parametrisation and optimiser.

| T | interaction bound | GRAPE, DD seed (seed fidelity) | GRAPE, random | CRAB |
|---|---|---|---|---|
| 80 us | 40 us | 0.590 (0.290) | 0.500 | 0.459 |
| 120 us | 40 us | 0.693 (0.366) | 0.500 | 0.500 |
| 160 us | 40 us | 0.528 (0.027) | 0.500 | 0.500 |
| 240 us | 40 us | 0.631 (0.330) | 0.500 | 0.477 |

0.5 is the trivial value (identity on one branch). 150 L-BFGS iterations per run;
`nv_control_part5.json`.

**Readings:**
- Neither solver found a high-fidelity syndrome map at 2-6x the bound; random starts stay at
  the trivial value. This shows how hard the landscape is, not that no gate exists.
- The DD-only construction needs 1133 us (28x the bound) for 0.9997.
- The solvers bracket the achievable time from above; the bound brackets it from below. The
  300 K verdict does not depend on where in that range the true optimum lies: even at the
  bound, the T1 floor fails (§4).

## 7. What is not closed (claim 3)

| route | why it is outside the model | first test |
|---|---|---|
| A different mediator than the NV electron (e.g. a nuclear-nuclear gate through a third spin with a long T1) | no electron T1 exposure; but 13C-13C couplings are Hz-scale | none cheap |
| Readout that does not cycle the electron optically (e.g. spin-to-charge or photoelectric readout) | changes the readout leakage, not the gate floor | — |
| High field (B >= 3 T) with strongly coupled pairs | leakage ~ 1/B^2 allows larger A_perp, hence faster gates; gate floor x 1/6, still above budget at 300 K | — |
| Heralding electron T1 jumps into +1 (about 50-67 % of jumps) as erasures | could raise the tolerable gate error; not modelled | — |
| The native 14N as a control resource | it cannot mediate 13C gates (14N-13C couplings ~ Hz-100 Hz); useful only as a readout ancilla and electron-state store; it does not shorten the entangling time | — |
