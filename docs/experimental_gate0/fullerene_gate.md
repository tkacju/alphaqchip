# Fullerene gate (Gate 0, WS4): provenance, specimens, the swap constraint, requirements

Date: 2026-10-13.

**Script:** `scripts/gate0_fullerene_gate.py`.

**Data:** `docs/experimental_gate0/data/fullerene_gate.json` (193 s).

**Specimens:** `configs/registry/specimens.yaml`.

**Tags:** [V] measured (cited), [D] derived, [N] numerical, [A] assumption, [—] unknown.

**Status of the island gate: CLOSED** until:
- a cleared specimen source;
- an M4a quotation;
- M4a results meet §5.

**Nothing here confirms access to a specimen, a partner or a quote.**

## 1. Brown et al. 2011: verified provenance and exact definitions

**Source checked.** R. M. Brown, A. M. Tyryshkin, K. Porfyrakis, E. M. Gauger, B. W. Lovett,
A. Ardavan, S. A. Lyon, G. A. D. Briggs, J. J. L. Morton, "Coherent state transfer between an
electron- and nuclear spin in 15N@C60":
- published as Phys. Rev. Lett. 106, 110504 (2011), doi:10.1103/PhysRevLett.106.110504;
- read in full from arXiv:1011.5157v2 (24 Nov 2010; 5 pages and an 8-page supplement) on
  2026-10-13. PDF SHA-256 `3647172f6d2594d7663f5cf30abf81467c22149baa64cadd5b4d201ff9651b91`.
- Page numbers below refer to that PDF.

| quantity | value | exact definition and conditions | where |
|---|---|---|---|
| sample | dilute 15N@C60 in a C60 matrix, 2.5e15 spins/cm3 | arc discharge and ion bombardment; HPLC-purified; quartz tube pumped for hours to remove O2 | p.1-2 |
| instrument | X-band (9-10 GHz) Bruker Elexsys, Oxford CF935 helium-flow cryostat; ~0.35 T | mw pi 80 ns (TWT); rf pi 10 us (500 W) | p.2 |
| linewidths | ESR < 0.6 MHz; NMR 15 kHz | intrinsic sample linewidths | p.3 |
| T2e (inner coherence) | 160 us at 10 K (Hahn); 190 us extended to 300 us in the theta2 -> 0 limit | instantaneous-diffusion analysis; dipolar coupling 2.5 kHz | p.2-3, Fig. 1b; Suppl. p.6 |
| **T2n (15N)** | **135 +- 13 ms at 10 K** | monoexponential decay of the echo vs storage time 2 tau_n; the nuclear coherence lives in the m_S = +-1/2 manifolds | p.3, Fig. 3 inset |
| T2n vs temperature | ~0.6 T1e at 50-80 K; a secondary mechanism caps it at ~130 ms below 50 K | T1e from inversion recovery, Arrhenius (Orbach) | p.3, Fig. 3 |
| T2n in m_S = +-3/2 | "of similar order" as in +-1/2 | measured only where T1e > T2n (direct rf pi/2 on the +3/2 manifold, selective echo readout) | Suppl. p.9 |
| nuclear dipolar coupling | << 25 Hz | no change in T2n when the nuclear refocusing pulse is shortened (20 K) | p.3, Fig. 1b |
| **two-way transfer, process fidelity** | **chi_II = 0.88** | **process tomography** of electron -> 15N -> electron, inputs +-X, +-Y, +-Z. The recovered states are compared with an ordinary Hahn echo of the same electron dephasing time (tau = tau_e1 + tau_e2, 140 us). Includes losses at storage, retrieval and during storage; excludes state generation and measurement. Fidelity of chi against a perfect identity | p.3, Fig. 2; Suppl. p.7, p.11 |
| two-way state fidelities | +X 0.898, +Y 0.893, +Z 0.956, -X 0.895, -Y 0.899, -Z 0.940 (identity, a mixed state: 0.998) | F = <psi\|rho_1\|psi> | Suppl. Fig. 8 |
| four-way (re-store) | 0.786-0.904 for the axial states; their square roots match the two-way values | — | Suppl. Fig. 9 |
| **"~94 %" with BB1** | **0.937, the +X STATE fidelity** | BB1 microwave pulses in both the reference and the transfer sequence, **+X input only**; no process tomography with BB1 | p.3; Suppl. p.11-12, Fig. 10 |
| the authors' attribution | "errors in the transfer pulses" | further improvement expected with composite rf pulses | p.3 |
| temperature of the tomography | not stated | — | — |

**Corrections to the repository:**
- The 94 % is not a two-way process fidelity. `configs/architecture/fullerene/n15_c60_literature.yaml`
  (`en_gate`), `configs/strict/nc60_library.yaml` (`transfer_control_error`) and
  `docs/phase4/m4a_lab_protocol.md` §1 call it one.
  - The derived one-way error 0.03 = 1 - sqrt(0.94) therefore rests on a single state with
    BB1.
  - The plain-pulse process fidelity 0.88 gives a one-way process infidelity of ~0.06.
  - Historical files keep their values. Correction comments are added in the two YAML files,
    and the registry records the claim as superseded (STRICT-TRANSFER-ERROR ->
    G0-SWAP-CONSTRAINT).
- Phase IV's M4a document says the nuclear coherence was "stored in the m_S = +1/2
  manifold". The transfer sequence ends in m_S = +1/2 (rf pi on the +1/2 transition, then a
  mw pi selective on m_I = -1/2); the supplement speaks of the +-1/2 manifolds. No number
  changes.

## 2. Specimens: do not transfer results between them

| id | specimen | exists | measured | 5-20 K unknowns | supply |
|---|---|---|---|---|---|
| S-15N-C60-PRISTINE | 15N@C60 in C60 | yes | T2n 135 ms (10 K), transfer 0.88 | — (M4a control) | not established |
| S-14N-C60-PRISTINE | 14N@C60 | yes | room-temperature T1 and T2 only | 14N T2n in every manifold | not established |
| S-14N-C60-C9H8O | 14N@C60-C9H8O derivative (powder, ~7e-3 % filled) | yes, one laboratory | D 17.17 MHz, E 0.39 MHz, A 15.86 MHz, ENDOR lines, room-temperature T1 174-273 us, T2 7.63 us | everything (T1e, T2e, T2n, transfer) | not established; the institution must be confirmed (recorded as NUDT, unverified) and screened first (`collaboration_gating.md` §2) |
| S-15N-C60-C9H8O | 15N-labelled derivative | not reported | — | — | synthesis needed |
| S-D-C60-C9H8O | deuterated derivative (island H1) | hypothetical | — | — | synthesis needed |

## 3. What ensemble transfer data say about a single-molecule swap [D, N; parts A-B]

**From Brown's state fidelities:**
- **Process fidelity.** The average over the six axial states, F_avg = 0.9135, gives a
  process fidelity of 0.870 by F_pro = (3 F_avg - 1) / 2. That matches the reported 0.88.
- **Coherence factor.** The transverse states give a two-way coherence factor c = 0.79; the Z
  states give a population error of 5.2 %.

**Decomposition:**

| contribution | two-way share | basis |
|---|---|---|
| electron decoherence during the two 10 us rf pi pulses (not in the Hahn reference) | 31-57 % of the coherence loss | c_T2 = exp(-2 t_rf / T2e), with T2e between 300 us (extrapolated) and 160 us (Hahn) |
| microwave-pulse errors | 38 % of the +X loss | BB1 raises +X from 0.898 to 0.937 |
| rf-pulse errors, population errors, other | the rest | no composite rf pulses were used |

**Readings:**
- **The ensemble number is a ceiling for this sample, field and pulse set, not a
  single-molecule value.** With perfect pulses the same sequence keeps a one-way floor of
  1.6-3.0 % from T2e alone.
- **The island assumes 1.2e-3 per swap.** That is the T2-limited term t_swap / (2 T2) with
  T2 = 2.09 ms (deuterated derivative under DD, a CCE prediction [H1]) and t_swap = 5.0 us,
  and it assumes perfect pulses.
- **With pristine-like coherence the same swap's floor is 0.8-1.6 %**: 7-13x the assumption,
  before any pulse error.
- **What ensemble data can determine:** T2e and T2n of the actual specimen, the T2e floor of
  a given swap duration, and composite-pulse ensemble fidelity.
- **What they cannot determine:** a single molecule's pulse calibration error, B1 at the
  molecule, or the effect of the island's low field and the NV coupling.

## 4. What the island needs, under the corrected models [N; part C]

**Model:**
- Phase IV periodic sampler, Protocol A, design (b) (data in the nitrogen), repair every 2
  rounds;
- complete flag-reset channel; d = 5 and 7 (unaffected by the decoder correction);
- 40k and 24k shots.

| single-molecule swap error | Lambda 5->7 at T2n 17 ms / 100 ms / 135 ms | eps_L(7) / matched one-nitrogen memory |
|---|---|---|
| 1.2e-3 (assumption H3) | 1.12 / 1.55 / 1.55 | 1.10 / 1.11 / 1.19 |
| 4e-3 | 1.06 / 1.35 / 1.39 | 1.48 / 1.98 / 2.21 |
| 1e-2 | 0.99 / 1.19 / 1.13 | 2.58 / 4.88 / 5.83 |
| 3e-2 (Brown's one-way error, plain pulses) | 0.84 / 0.93 / 0.90 | 7.7 / 22.9 / 28.1 |

**Requirements (model-internal, conditional on H1-H9):**
- **Lambda > 1.3 needs a single-molecule swap error <= ~4e-3 and T2n >= 0.1 s.**
- **At ~1e-2 the island barely suppresses errors** (Lambda 1.1-1.2).
- **At the ensemble value it fails** (Lambda < 1).
- **Break-even with the matched memory needs d >= 9 and the 1.2e-3 assumption** (Phase IV);
  no point beats it at d = 7.
- **A longer T2n does not help break-even.** It also lengthens the matched memory: the ratio
  at d = 7 worsens from 1.11 at 0.1 s to 1.19 at 0.135 s.
- **The swap is the decisive single-molecule parameter.** Its ensemble analogue already sits
  in the failing region unless T2e under the swap is >= 2 ms and pulse errors are <= ~1e-3.

## 5. M4a: what it must measure to authorise anything

Specification: `m4a_specification.md`. It is the Phase IV protocol with these Gate 0
corrections:
- **The island's storage manifold.** T2n is measured for 14N in the derivative's m_S = +-3/2
  manifold (ENDOR lines 22.8 and 24.9 MHz at room temperature, 0.35 T; recheck at 5 K).
  Pristine 15N@C60 is the calibration control.
- **The transfer decomposition, not just a fidelity:**
  - T2e under the transfer conditions;
  - QPT with plain, BB1 and composite-rf pulses;
  - the rf pi duration (a short, high-B1 rf pi is needed: with a 10 us pi the T2e floor alone
    is 1.6-3 %).
- **Island-relevant thresholds:**

| quantity | go | stop |
|---|---|---|
| T2n (14N, derivative, +-3/2, 5 K) | >= 0.1 s | < 17 ms |
| intrinsic swap floor t_swap(island) / (2 T2e(derivative, 5 K)) | <= 1e-3 | > 4e-3 (Lambda < 1.35 even with perfect pulses) |
| composite-pulse ensemble two-way process fidelity | reported against the floor; it does not authorise single-molecule work on its own | — |

## 6. Collaboration and stop rules

`collaboration_gating.md`:
- NDA, IP and export control come before any exchange;
- the derivative's source needs restricted-party screening, and there is a clean alternative
  (EU synthesis);
- five stop rules with review dates.

**Without a cleared specimen source and a quoted ENDOR partner, M4a does not run and the
island stays closed.**
