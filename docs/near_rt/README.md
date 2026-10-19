# Near-room-temperature architectures with the endohedral-fullerene molecules (2026-10-19)

Branch `near-rt-architectures`, stacked on `real-physics` (PR #18). Nothing is merged.

**Question (user, 2026-10-19).** After the full-physics recalculation closed the island as
specified, find new candidates near room temperature, or a different wiring or architecture
that uses the fullerene molecules, and make it work.

**Method.** Not a broad search: every candidate must defeat a named failure mode of
`docs/arch_program/A_failure_map.md`. Every number is one of:
- [M] measured, with a reference;
- [N] computed here, with the script;
- [A] an assumption.

Nothing here is measured for this project, and nothing is externally reviewed.

## Summary

1. **Room temperature is blocked by entropy removal, not by layout.**
   - The N@C60 electron T1 is 174 us at 295 K [M], while every known single-spin readout at
     300 K takes >= 1 ms [M]. The NV laser also destroys the N@C60 signal at 300 K [M].
   - Designs that compute with the molecule's electron (the island included) stop working at
     about **13 K** [N] (Fig. 1A), whatever the wiring.
2. **The highest-temperature design that closes on paper is a different wiring:**
   - NV centres are the computing cells (NV + its 15N + protected 13C pairs);
   - N@C60 molecules are the wires between cells;
   - a noisy-network surface code purifies the links (Nickerson, Li and Benjamin 2013: links
     with ~10 % error are fine if cell operations stay below 0.82 %).

   | gates and readout | the cells close up to |
   |---|---|
   | today's demonstrated gates | **~118 K** at 1 T, **~142 K** at 3 T (liquid nitrogen / Stirling) |
   | optimal-control gates at 3 T | **~203 K** |
   | plus ~10x brighter NV readout | **~269 K** |

   Molecular links of 50-100 nm stay below 10 % error up to **~150-220 K**, but only in a
   proton-free matrix [N].
3. **At 4-10 K the island is repaired.** An echo-protected swap on a 15N-labelled derivative
   gives 1.9-2.4e-3 per swap and **Lambda 1.39-1.44** [N]. No noise tracking is needed, and
   linear rf suffices. The existing 14N derivative still fails (~0.4 per swap).

![Temperature ladder](figures/fig1_temperature_ladder.png)

## 1. The constraint every near-room-temperature design must beat

A QEC round must read out or reset every ancilla. The data must survive that.

| quantity | 295 K | 150 K | 77 K | 4-10 K | source |
|---|---|---|---|---|---|
| N@C60-C9H8O electron T1 | 174 us | 0.77 ms | 3.3 ms | 0.14-0.34 s | [M] law (Chen 2026), `arch.hybrid.molecule_t1` |
| NV electron T1 | 5.7 ms | 0.11 s | 10 s | 26 s | [M] Cambria 2023 fit, `spin.nv_relaxation` |
| single-shot NV readout, 0.5 % | 1.5-8.8 ms (non-resonant) | same | same | 0.25 ms (resonant, <= ~10 K) | [M]-based photon model |

**Consequences:**
- **A molecular electron qubit** must survive its own NV readout. That fails above ~13 K
  [N, class A].
- **Storing in the molecule's nitrogen** does not help: T2n <= T1e (failure mode F1).
- **The NV's nuclear memories survive** a ms readout up to ~100-200 K, because the NV T1 is
  seconds below 100 K. That is why the NV must be the cell and the molecule the wire.

## 2. Candidate 1: the NV-fullerene network ("liquid-nitrogen class")

**Architecture.**
- **Cells (nodes):** one NV (electron, its 15N, 2-4 13C forming protected pairs).
  - The 15N is the communication qubit.
  - The 13C pairs are the memory.
  - Readout is non-resonant repetitive readout of the 15N.
- **Links:** chains of N@C60 molecules at 2-3 nm spacing between the cells, with alternating
  species (A/B, e.g. 14N(m_I = 0) and 15N, or N@C60 and P@C60). They are driven by global
  species-selective pulses (the Benjamin/Lloyd global-control scheme), so molecules are never
  addressed individually.
  - The molecule's electron T1 matters only during the microseconds of a transfer, not during
    the readout.
- **Error correction:** the noisy-network surface code (Nickerson, Li and Benjamin,
  Nat. Commun. 4, 1756 (2013)).
  - Links are purified by local operations.
  - The threshold is <= 0.82 % for initialisation, gates and measurement inside a cell, with
    link errors of >= 10 %.

**The cell error budget** [N] (`scripts/nearrt_ladder.py`, `class_c_opt`):
- **Gates:** four electron-mediated gates per round. The NV T1 floor follows the Phase III
  event model.
  - The gate time is k / A_perp: k = 12 for the demonstrated DD-only CNOT (Phase IV, 1133 us
    at 10.9 kHz), k = 2 for optimal control near the interaction bound.
- **Memory leakage** during the cell's own readout: leak = c N (A_perp / gamma B)^2. Here
  c = 2.6, the P10 fit on 257 computed pairs (`docs/real_physics/README.md` §5), and N is the
  number of readout repetitions.
- **The coupling A_perp of the memory pair is optimised** at each temperature (faster gates
  against more leakage).

| scenario | 77 K | 150 K | ceiling (0.82 %) |
|---|---|---|---|
| DD gates (k = 12), 1 T, solid immersion lens | 1.1e-3 (A_perp 6 kHz, 2.1 ms gate) | 2.1e-2 | **118 K** |
| DD gates, 3 T | 5.1e-4 | 1.0e-2 | **142 K** |
| optimal-control gates (k = 2), 3 T | 1.5e-4 | 3.1e-3 | **203 K** |
| the same + 3 photons per shot (~10x brighter) | 7.1e-5 | 1.5e-3 | **269 K** |

**The link error budget** [N] (`link_error`):
- **Per hop:** three controlled operations of ~1/J, where J = 52 MHz nm^3 / a^3.
- **Decoherence:** T2e = min(T2 of the bath, 2/3 T1e(T)).

| link | 77 K | ceiling (10 %) |
|---|---|---|
| 100 nm, 3 nm spacing, deuterated matrix (bath T2 2 ms [A, CCE]) | 2.6 % | **153 K** |
| 50 nm, 3 nm spacing, deuterated | 1.3 % | **210 K** |
| 100 nm, 2 nm spacing, deuterated | 1.1 % | **221 K** |
| 100 nm, 3 nm spacing, protonated (16.7 us, CCE) | 96 % | never |

**What this candidate needs** (none of it measured):

| requirement | why | status |
|---|---|---|
| NV readout of the 15N at >= 99.2 % in ~1.5 ms at 77 K | cell measurement error <= 0.82 % | [H]: room-temperature demonstrations reach 92-96 % in ms-100 ms (Neumann 2010, Dréau 2013); needs a solid immersion lens and a nuclear T1 under light >= ~1 s at 1-3 T |
| electron-nuclear gates near the speed bound (k ~ 2) | the 150-200 K variants | [H]: Phase IV's GRAPE did not find them at 2-6x the bound |
| N@C60 T2e at its T1 limit in a proton-free matrix, 77-200 K | link coherence | [H]: test M1/M4c below |
| ordered chains of 15-50 endohedral fullerenes, alternating species | links | [H]: N@C60 is made at 1e-5 to 1e-4 per C60 and purified only in small amounts; inside carbon nanotubes T1 is much shorter (Tóth 2008), so tubes are a poor host |
| N@C60 photostability next to NV readout light at 77-200 K | F2 | [H]: the signal is lost at 300 K under the laser (Pinto 2020); 77-200 K unmeasured |
| optical isolation between cells (no stray readout light on data NVs) | memory | engineering |

**Why it is new for this project:**
- **The links:** the architecture programme rejected dipolar inter-island links (F7) and NV
  ancillas (F9). Molecules as short, globally driven wires are a different coupling channel.
  They only have to deliver ~90 % links, because the network purifies them.
- **The cells:** NV registers with nuclear memories, which Phases III-IV modelled at
  room temperature, sit at 77-150 K, where their T1 is no longer binding.

**Relation to Yao et al. 2012** (Nat. Commun. 3, 800, "room temperature" NV architecture):
- Their dark-spin chains (implanted nitrogen, 16-18 nm apart, ~10 kHz couplings) are slow. They
  need an NV T1 of ~100 ms, which the measured law gives only below ~160 K.
- Molecular chains at 2-3 nm are ~1000x faster per hop, so the cells, not the wires, set the
  temperature ceiling.

## 3. Candidate 2: the island v2 (4-10 K, pulse-tube cryocooler, no dilution refrigerator)

**What changed.** The island's swap, simulated pulse by pulse (PR #18), failed as specified:
- 0.41 per swap for 14N;
- 1.2e-2 for 15N, from the island's own quasi-static noise.

**The fix [N]** (`alphaqchip.realphys.island_swap.one_way_echo`): an echo-protected swap.
1. An rf pi/2 on the m_S = +1/2 nuclear line.
2. A two-tone microwave pi on both central lines.
3. An rf pi/2 on the m_S = -1/2 nuclear line, phase-calibrated.
4. A selective microwave pi.

The electron-coherence phase of the first half is undone in the second.

| swap (0.15 T, the island's noise) | error per swap | Lambda (d 5->7), Gate 0 sampler |
|---|---|---|
| 15N, plain, circular rf 6 mT | 1.24e-2 | 1.10 |
| **15N, echo, circular rf 6 mT** | **1.86e-3** | **1.44 [1.33, 1.55]** |
| **15N, echo, linear rf 6 mT** | **2.35e-3** | **1.39 [1.29, 1.49]** |
| 14N (the derivative that exists), echo | ~0.41 | < 1 |

![Island v2 swap](figures/fig2_island_v2_swap.png)

**Requirements:**
- **A 15N-labelled derivative** (not yet made).
- **The island's other hypotheses H1-H9**, unchanged and unmeasured.
- It still does not beat the matched one-nitrogen memory at d = 7 (1.29-1.44x).

**Open:** a 14N-specific storage protocol (spin 1, deterministic-phase tracking or optimal
control). That would remove the need for isotope labelling.

## 4. Candidate 3 (research track): transient-electron molecular registers at room temperature

**Idea.**
- **Data in nuclear spins** of a diamagnetic molecule: no permanent electron, so no electron-T1
  limit.
- **A photo-excited triplet** (a chromophore or the C60 cage itself) provides:
  - initialisation (spin-polarised intersystem crossing);
  - fast gates (Filidou et al., Nat. Phys. 8, 596 (2012): a C60-triplet-mediated nuclear
    CPHASE in 220 ns, Bell fidelity 65 %, at cryogenic temperature);
  - optical readout (room-temperature ODMR of molecular triplets: Mena et al., PRL 133, 120801
    (2024), ~10 % contrast; Mann et al., JACS 2025, ~40 %; luminescent radicals, Gorgon et al.,
    Nature 2023).
- **Light-switchable coupling between molecular qubits** persists to room temperature in
  vanadyl-porphyrin systems (Privitera et al., JACS 2024; 2026).

**Room-temperature gap** [N from M], `class_d_room`:

| quantity | today at 295 K | needed | factor |
|---|---|---|---|
| triplet T2 during a gate (220 ns) | 1.17 us (pentacene, protonated) -> 17 % per gate | >= 44 us -> 0.5 % | ~38x |
| optical initialisation | sublevel populations 0.76 / 0.16 / 0.08 -> 65-81 % polarisation | >= 99 % | algorithmic cooling or new chromophores |
| single-molecule single-shot readout | not demonstrated (ensemble ODMR only) | required | a breakthrough |

This is the only route to true room temperature that does not need a 1000x faster spin
readout. It is a chemistry and photophysics programme, not an engineering one.

## 5. What true room temperature would need

| missing number | today | needed | for |
|---|---|---|---|
| single-spin readout of N@C60 at 300 K | >= 1 ms | <= 1 us (1000x) | any molecular-electron design |
| NV readout photons per shot | ~0.3 (solid immersion lens) | ~3 (10x) | NV cells at ~270 K |
| electron-nuclear gate speed vs the bound | k ~ 12 demonstrated | k ~ 2 | NV cells at ~200 K |
| N@C60 T2e at 300 K | 7.6 us (Hahn, protonated derivative) | ~116 us (the T1 limit) | links at 300 K |
| molecular triplet T2 at 300 K | 1.17 us | >= 44 us | transient-electron registers |

## 6. Decision (lean path)

| step | cost | decides | label |
|---|---|---|---|
| **M-LN2 test:** N@C60 T1e and T2e at 77-200 K in a proton-free matrix, plus photostability under 532 nm light at 77 K (extends M4a/M4c) | EUR 10-20k, one EPR laboratory | links; failure mode F2 | [Reversible] |
| **NV 15N repetitive readout at 77 K and 1-3 T** (fidelity vs time) | one NV laboratory with a cryostat | cell measurement error | [Reversible] |
| internal simulations: optimal-control NV-13C gates at 3 T (k -> 2); an exact global-control chain transfer (S = 3/2, crowding, unpolarised chain); a 14N storage protocol | internal | the 150-200 K variant; link design; the need for 15N labelling | [Reversible] |
| chemistry enquiry: a 15N-labelled derivative; ordered endohedral oligomers | an email | island v2; links | [Reversible] |
| no fabrication or single-molecule spend before the tests above | - | - | [Hard to Reverse] if started |

**Recommendation:**
- **Primary track:** candidate 1 at liquid-nitrogen temperature (77-120 K), with a 150-200 K
  stretch target.
- **Fallback:** candidate 2 at 4-10 K.
- **Long horizon:** candidate 3 (room temperature).

## 7. Limits

- **The NV cell model** combines Phase III-IV physics (the readout channel, the leakage law,
  the T1 event model) with a gate-time constant k. k = 2 is not demonstrated.
- **The link model is analytic** (3/J per hop, T2e decoherence). An exact simulation of an
  S = 3/2 global-control chain (crowding, unpolarised chain) is the next step.
- **The network threshold (0.82 %) is taken from Nickerson et al. 2013,** not recomputed here.
- **The island v2 numbers use the island's own noise assumptions (H1)** and the unchanged
  Gate 0 sampler.

## Reproduction

| step | command | output |
|---|---|---|
| ladder and budgets | `PYTHONPATH=src python scripts/nearrt_ladder.py` | `results/near_rt/ladder.json` -> `data/ladder.json` |
| echo swap scan | `PYTHONPATH=src python scripts/nearrt_echo_swap.py` | `data/echo_swap.json` |
| island v2 Lambda | `PYTHONPATH=src python scripts/nearrt_island_v2_lambda.py --workers 2` | `data/island_v2_lambda.json` |
| figures | `PYTHONPATH=src python scripts/nearrt_figures.py docs/near_rt/figures` | `figures/` |
