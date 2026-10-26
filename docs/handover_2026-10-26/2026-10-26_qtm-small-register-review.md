# Can the platform deliver a small register for Vineet's quantum-finance use cases? Review of "Quantum banking system for secure cash withdrawal" (QTM)

Date: 2026-10-26
Source read: `TSGP 1.0/quantum_ATM_QTM.pdf` (V. Kumar, 6 pages, September 2026; Charles University /
QuuQ). Question (user): can we use this to at least have a small output register, for use cases such
as the quantum-finance ones Vineet proposes?

## Three-line summary

1. **A small register is the easiest thing the platform makes.** One NV cell is already a 3–10-qubit
   register (electron + ¹⁴N/¹⁵N + ¹³C spins; Dutt 2007 and Neumann 2008 at room temperature, Bradley
   2019 with ten qubits and one-minute memory at 3.7 K). A 77 K register with electrode readout falls
   out of the Gate 1 readout package (EUR 0.5–1 M); a room-temperature optical version costs
   EUR 0.1–0.2 M in any NV lab, including DiagnostiQS's. No fault tolerance is needed.
2. **But the QTM protocol as written does not get its security from the quantum token.** The token is
   prepared *and* measured inside the same terminal within one transaction, under parameters the bank
   already knows; the card never carries a quantum state (the paper says so: tokens are generated on
   demand because NV coherence cannot hold a state for weeks). An adversary never touches the quantum
   state, so no-cloning protects nothing; the real authentication is the classical physical signature
   (Raman, photoluminescence, defect image) plus the bank's secrets, i.e. a physically unclonable
   function (PUF) with classical challenge–response. The paper's chip (3 × 3 mm DNV-B14, 4.5 ppm NV,
   T₂ = 10 µs) is also an *ensemble*, on which a per-card three-qubit register with a hash phase on "a
   nearby ¹³C" is not defined.
3. **The strong version is a quantum-PUF card plus QRNG, and it is a real small-register product**:
   the bank enrols the ¹³C hyperfine fingerprint (A∥, A⊥ of the nuclei around a few addressable NVs),
   which is random, atomically fixed and unclonable; the terminal reads it by ODMR or electrode
   readout; challenges choose which NV and which coupling to probe. This needs single-NV addressing
   and readout, exactly the platform's experiments 1–3, and nothing more. ATMs are the wrong first
   market (declining network, lasers in ATMs); hardware root-of-trust, anti-counterfeiting and
   defence authentication are where PUFs sell.

## 1. What the paper proposes

- QTM card: a diamond chip replacing the EMV chip (Thorlabs DNV-B14, 3 × 3 mm, 4.5 ppm NV,
  T₂* = 0.5 µs, T₂ = 10 µs). QTM terminal: an ATM with laser, microwave, modulators and detectors.
- Token: p response qubits in random X/Z bases, q reference qubits with SHA-256-derived phases
  e^{i2πH(s,x)}, r support qubits; prepared on demand under bank instructions; verified by projective
  measurement in the prescribed bases. Physical realisation (p, q, r) = (1, 1, 1): NV electron, a ¹³C
  (phase by virtual Z), the ¹⁴N; initialisation by optical pumping and polarisation transfer.
- Card identification: a measured physical signature compared with the enrolled one, S(F_t, F₀) ≥ τ.

## 2. Technical assessment

| point | finding | confidence |
|---|---|---|
| security role of the quantum token | none beyond classical challenge–response: prepared and measured in the same trusted terminal; the secret is the bank's classical parameters; no state is ever in the adversary's hands | High |
| the ensemble chip vs a register | a 4.5 ppm ensemble averages over ~10⁸ NVs with inhomogeneous ¹³C couplings; "a nearby ¹³C with phase Δ" is a single-NV concept; the realisation section needs single NVs (then the chip is a different product: single addressable NVs under electrodes) | High |
| what is physically unclonable | the ¹³C hyperfine fingerprint of single NVs (couplings set by which lattice sites hold ¹³C; atomically fixed; ~10–100 distinguishable couplings per NV; cloning would require placing nuclei at chosen lattice sites) and, more weakly, the optical/Raman signature | Medium-High |
| feasibility of a small register | demonstrated: 2–3 qubits at RT (2007–2008), 10 qubits at 3.7 K (2019); on our platform a by-product of experiments 1–3 | High |
| terminal cost | a confocal NV spectrometer today EUR 50–200 k; with electrode readout chips and a diode laser, EUR 5–20 k [A]; fingerprint readout in seconds | Medium |
| market | ATMs: wrong (network shrinking, EMV + tokenisation adequate, lasers in street hardware); PUF-class markets: hardware root-of-trust, anti-counterfeiting of high-value goods and pharma, defence authentication, SIM/HSM; QRNG as an add-on | Medium |
| "quantum finance" computation (Monte Carlo, option pricing, optimisation) on a small register | no advantage; those need fault tolerance and are weak even then (Hoefler et al. 2023) | High |

## 3. What to do with it

1. **Reframe with Vineet**: the paper's contribution is a diamond-PUF authentication protocol; make the
   ¹³C hyperfine fingerprint of single NVs the token, keep the basis-randomised measurement as the
   challenge, drop the claim that the on-demand token adds quantum security, and replace the ensemble
   chip with a few addressable NVs. This is a stronger, publishable paper and a product line.
   [Reversible]
2. **Demonstrate it inside Gate 1**: experiments 1–3 at 77 K (or a RT optical version first) produce
   exactly the register and the fingerprint readout; cost is already in the EUR 0.5–1 M package.
3. **Partner fit**: DiagnostiQS builds NV chips for sensing; a PUF card is a sensing-class chip. It is
   a natural joint product that does not touch the computing field.
4. **Do not sell it as quantum finance computation**; sell it as quantum-grade authentication and
   randomness. Lean path: a RT fingerprint demo on an existing NV lab setup (EUR 0.1–0.2 M).

## 3a. Would it fund the physics programme? (user question, 2026-10-26)

**No, not in time and not in size; it can fund the *story* and open non-dilutive channels.** [A]

| line | what it is | revenue at maturity (year 3–5) | gross profit | note |
|---|---|---|---|---|
| lean | PUF cards + readers in one niche (defence or pharma lot authentication): ~5,000 cards/yr at EUR 100, ~50 readers at EUR 10 k | ~EUR 1 M/yr | ~EUR 0.5 M | below the product team's own cost |
| base | 20,000 cards/yr, 300 readers, QRNG add-on | ~EUR 5 M/yr | ~EUR 2.5 M | about break-even after a EUR 1.5–2 M product team |
| bull | licence to a secure-element / HSM vendor (upfront EUR 1–3 M + royalties) plus defence contracts | EUR 5–15 M/yr | EUR 3–8 M | the only version that contributes cash |

Against the need: the seven experiments cost EUR 4–18 M in the next 12–15 months; the programme
EUR 60–150 M over 3–4 years. Even the bull case delivers EUR 2–10 M in years 3–5: 2–10 % of the
programme, arriving after the experiments must already be done. Building the product itself costs
EUR 1–3 M (chip, reader, security certification, pilots) and competes for the same people and money;
and, like the sensing rung the judges rejected, it produces no data on experiments 4–6.

Why the market is a niche: silicon PUFs (SRAM-based) are essentially free and already standard in
secure elements; a diamond PUF wins only where atomic-level unclonability and a EUR 5–20 k reader are
acceptable: hardware root-of-trust for defence, high-value anti-counterfeiting, art and pharma lot
authentication. The QRNG market is contested (ID Quantique, Quantinuum's Quantum Origin and others).

**What it does fund.** (1) A first measured, understandable product demo that helps close the
pre-seed and seed (traction, not revenue). (2) Non-dilutive channels that a pure physics programme
cannot reach alone: NATO DIANA (authentication and secure-hardware challenges; accelerator grants of
EUR 0.1–0.3 M plus follow-on), EDF and the Czech MoD, which fund demonstrators; a Chips Act pilot-line
story (a chip product). (3) The DiagnostiQS partnership, since a PUF card is a sensing-class chip.

Decision: treat the PUF as a demo and a grant vehicle inside Gate 1, with a product team only if a
licensee or a defence customer pays for it first. [Reversible]

## 4. Second opinion

| dimension | confidence | reason |
|---|---|---|
| technical rigour | High on the security critique (it follows from the protocol's own structure); Medium on the PUF proposal (fingerprint entropy and long-term stability need measurement) |
| business viability | Medium-Low for ATMs; Medium for PUF/root-of-trust markets, which are real but served by silicon PUFs |
| risk / blind spots | Medium: the CTO's paper is being critiqued; present it as strengthening, with the quantum-PUF path as the upgrade |

Fundraising lens: a working single-NV register with electrode readout at 77 K is the first
measured result of the company; a PUF demo on top is a cheap, understandable product story, and
it must not distract from experiments 4–6.
