# Second-opinion review of Phase III

Date: 2026-10-12. This is the automatic second-opinion pass (project rule). It is an
adversarial reading of the Phase III documents and data by the same author. An independent
reviewer is preferable before any external use.

## Scores

| dimension | confidence | why |
|---|---|---|
| mathematical and technical rigour | **Medium-High** | see below |
| business viability | **Medium-Low** | no room-temperature QEC path in this architecture class. The only positive room-temperature element is a memory demonstration (E1): scientifically valuable and cheap, but not a product. The island still depends on single-molecule capabilities that do not exist |
| risk and blind spots | **Medium** | listed below with their direction; none flips a room-temperature verdict |

**Rigour: strengths.**
- The explicit optical model is validated on four measurements plus an independent trajectory
  method.
- The noise projection is derived and checked by exact symmetric-pair protection.
- Gates are simulated exactly with hardware errors; speed limits are stated.
- The negative results rest on measured T1 and on lower bounds.
- Every channel in the QEC samplers comes from an explicit model.

**Rigour: weaknesses.**
- The NV0 coupling is assumed (a factor of 2 on the pair leakage).
- The gate design includes only one spectator pair.
- The island still rests on the Phase II Pauli and leakage model.

**Business viability is Low-Medium, but no revision round is needed.** The low score reflects
the physics outcome, not a gap in the analysis; revising the documents cannot raise it.

## The three most important challenges

### 1. Is the room-temperature NO-GO robust, or an artefact of one gate design?

The NO-GO rests on the electron T1 (5.4 ms, measured) during selective nuclear operations.

**Two loopholes were examined:**
- **(a) Faster selective gates.** A selective operation needs t ≥ 1/(2 df) (a speed limit,
  independent of pulse shape). With kHz-scale couplings that is ≥ 100 us, i.e. ≥ 1-2 % jumps.
  Stronger couplings shorten gates but raise readout leakage ∝ A_perp^2. The site scan shows
  no window where both are below 1e-3 at 300 K.
- **(b) Avoiding the unconditional RF rotation.** CROT-only parity checks leak the code space
  (derived). DD alone has no unconditional transverse rotation (a scan of 200,000 tau values).
  Global RF is not selective.

**Not examined:**
- other mediators (the NV's own nitrogen as a two-body mediator);
- photonic or charge-state readout schemes that avoid optical cycling of the electron.

They are listed as untested, not as closed.

**Direction of the remaining optimism:**
- one spectator pair in the CROT design (real registers are slower);
- uncorrelated readout leakage between pairs (it is actually correlated through one electron).

Both make QEC worse, so the NO-GO is robust.

### 2. Does E1 test what matters?

**E1 tests:**
- the protected-memory prediction (pair/single ratio 0.004-0.008);
- the model's largest uncertainty (the NV0 coupling).

It does not test the gate T1 costs, which decide room-temperature QEC. So E1 can reopen nothing
at 300 K.

**Its decision value:**
- it decides whether a ≤ 100 K NV-pair register is worth planning;
- it validates the readout model used everywhere.

This is stated explicitly in `experimental_protocols.md` and `hardware_decision.md`.

### 3. Is the island result (B3) a physical prediction?

The explicit repair replaces the free LRU parameter with simulated detection, repair, induced
errors and time. The island still inherits:
- H1-H9 (bath, T2n, readout, swaps, classes, tracking, crosstalk, placement);
- the Pauli-twirl approximation for coherent errors (the trajectory bracket).

B3 is therefore "the island under its hypotheses, with a physical LRU": a conditional
prediction, not a physical one.

**Result.** Lambda ≈ 1.9-2.0 (d = 5-9) with the repair every 1-2 rounds, against 0.92 → 0.48
without removal. The documents state CONDITIONAL and list each dependency. They give the
trajectory bracket as an expected ~20 % reduction, not a validated correction.

## Smaller items checked

| item | finding | status |
|---|---|---|
| readout pulse design (k x t_laser) | a 300 ns pulse at k ~ 1e7 does not repolarise; all results use repolarising blocks | resolved |
| accidental pairs | point-dipole dA ~ 0.1 Hz is an artefact; evaluated at dA = 0.3 kHz | resolved |
| aliasing of the 34 MHz satellite drive | fixed, with a regression test | resolved |
| `del` of a global in the island script | caught by lint before the run | resolved |
| best unencoded memory at 77-120 K | the room-temperature Maurer value is used; a colder illuminated memory may be better, which makes cold break-even harder | noted |
| Ren 2026 Supplemental Material | unavailable (arXiv omits it, APS 401); unknowns propagated | open |
| erasure-aware decoding of LRU flags | not implemented; the island results are conservative | open (an upside) |
| composite or adiabatic pulses for the NV flag | not modelled; detection 0.94-0.97 at 50 kHz NV noise could rise | open (an upside) |
