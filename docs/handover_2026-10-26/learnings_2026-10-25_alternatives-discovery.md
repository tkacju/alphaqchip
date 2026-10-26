# Alternatives to the 77 K NV–fullerene network

Date: 2026-10-25

**Sources:**
- arXiv sweep (159 records) and Zenodo sweep (80 records);
- Materials Project API screen (2,724 materials);
- PR #19 link and cell models, reproduced exactly;
- Kanai 2022 bath law.

Full report: `outputs/2026-10-25_alternatives-discovery.md`.

## Findings

1. **Electrode (photoelectric) readout is the biggest lever.**
   - Measured: single-NV tomography fidelity 0.995 ± 0.006 (arXiv:2603.16502).
   - Few-nm addressing is the authors' stated goal, not a result. Photocurrent delays slow the readout.
   - If electrodes resolve NVs 10–25 nm apart, direct NV–NV gates replace the wires. The gate error at 77 K is 4×10⁻⁶–5×10⁻⁴ (T₂ 0.6 s, Bar-Gill 2013).
   - **Confidence:** Medium-Low.
2. **The architecture is prior art.** NV registers linked by spin-chain wires are Yao et al., Nat. Commun. 3, 800 (2012).
   - It uses implanted P1 "dark spin chains", 16–20 nm spacing, disorder-tolerant transfer, and needs NV T₁ ≳ 100 ms.
   - The same protocols remove the need for ordered chains, but links take 1.5–12 ms.
   - **Confidence:** High (paper read).
3. **The wire spec at 295 K** (#19 link model) is T₁ ≥ 164 µs (50 nm at 2 nm pitch) to 739 µs (100 nm at 3 nm), for a 10 % link error. The bath must also be ≥ ⅔ T₁.
   - N@C₆₀ (174 µs) meets it only for the shortest, densest wire, with no margin (9.5 %).
   - COF radicals (T₁ > 300 µs at 298 K, arXiv:2506.03529) lift the 10 % caps by 45–90 K, if the bath is clean.
   - **Confidence:** Medium.
4. **A framework's own nuclei cap COF wires.** COF-5 bath T₂ (Kanai law):

   | COF-5 version | bath T₂ | limited by |
   |---|---|---|
   | as made | 22.5 µs | ¹H |
   | deuterated | 148 µs | ¹¹B |
   | deuterated, boron-free | 212 µs | ²H |

   Boron and nitrogen have no spin-0 isotope, so boronate frameworks can never be nuclear-spin-free.
   - **Confidence:** Medium (the law is near its fitted limit).
5. **Correction to the baseline: host matrix.** The #19 "deuterated matrix, 2 ms bath" assumption needs a carbon-only host.
   - The Kanai law gives 2.07 ms for solid C₆₀ and ~42 µs for toluene-d8 (outside its fitted range).
   - **Confidence:** Medium.
6. **Cells cap the temperature even with a perfect wire.**
   - With optimal-control gates: 160 K (1 T) and 202 K (3 T) with today's readout; 272 K and ≥ 350 K with 100× brighter readout.
   - Room temperature needs a better wire and ~100× readout at 3 T.
   - **Confidence:** Medium (#19 model).
7. **No host material beats diamond** (θ_D 2,218 K).
   - SiC (1,150 K) is next; MgO and silicates follow at ~900 K.
   - All stiffer alternatives contain B, N, Al or Be and cannot be purified.
   - The screen's SiC bath (1.14 ms) matches measured divacancy echoes (> 1 ms, Christle 2015; 1.3 ms, Seo 2016).
   - **Confidence:** High for the ranking, Low as evidence about any defect.
8. **Warm chip-to-chip links must be optical.**
   - Thermal occupation at 5 GHz: ~320 photons at 77 K. At optical frequencies: < 10⁻¹³ at 295 K.
   - The only lead: narrowband hBN spin emitters (sub-100 MHz lines 3–300 K, Dietrich 2020; > 25 % with RT spin readout, arXiv:2501.15341).
   - **Confidence:** Low.
9. **External signals.**
   - DARPA QBI: Stage C (7 Oct 2026) went to Atom Computing, Diraq, IBM and IonQ, plus Microsoft and PsiQuantum. No entry point now.
   - Partner lead: Miloš Nesládek (Hasselt + CTU Prague, Kladno), photoelectric NV readout.

## Mistakes and the rules that prevent them

| mistake | rule |
|---|---|
| A newest-first literature sweep would have missed Yao 2012, the key prior art | every sweep gets a "foundational papers" pass, checked against sources, before any novelty statement |
| Zenodo returned 80 records with ~4 relevant | do not use Zenodo as a primary search source for physics; use arXiv (plus journal APIs) |
| "deuterated matrix" was equated with a 2 ms bath | check every assumed bath T₂ with the Kanai law and the actual host composition |
| The Materials Project API rejected `exclude_elements` longer than 60 characters (HTTP 422) | filter element sets locally |
| `math.expm1` overflowed for optical photon occupations | use exp(−x) (log form) when hν/kT > 50 |

## Action taken

- Report, scripts and data were written (`outputs/2026-10-25_alternatives-discovery*`).
- The go-plan was annotated: the wire needs a carbon-only host.
- Memory was updated: prior art (Yao 2012) and the partner lead.

## Addendum: crypto-scale rethink (2026-10-25)

Report: `outputs/2026-10-25_crypto-scale-rethink.md`; numbers in `outputs/2026-10-25_alternatives-discovery/crypto_rethink_scan.py`.

10. **The cryptographic lens flips the architecture story.** Factoring with run-tradeoffs (Ekerå–Håstad s runs; Regev √n runs) needs many independent machines and abundant qubits, not a fast single machine. A 13,000-logical-qubit RSA chip is a 48–180 µm speck of diamond [N]; flood illumination takes 1–30 W; readout is 3–14 GB/s. Speed is bought with depth-optimised arithmetic: RSA-2048 ~1–18 days per run on ~25 dewars, ECC-256 hours–a week [N, first-order model].
    - **Confidence:** Medium-Low (depth model first-order; tradeoff counts recalled, not re-read).
11. **Pitch sets the round:** 10 nm → 77 µs of gates per round; 20 nm → 615 µs. Electrodes cannot be made at 10 nm; 20–40 nm (DRAM/NAND class) with block addressing is the compromise.
12. **Stark-gate addressing at 1 T:** 1 V across 20 nm shifts the NV by ~175 kHz (d_∥ = 0.35 Hz·cm/V, Dolde 2011); the transverse 17 Hz·cm/V term is suppressed at high field. Enough to gate cells out of a global drive; untested.
13. **The decisive gap is the NV–NV gate:** measured 0.67–0.82 pair fidelity vs ≤10⁻³ needed. No planned experiment attacks it. Add one.
14. **Rule:** a cryptanalysis purpose is the most export-sensitive framing (EU 2021/821 quantum controls); keep it internal / government-only; never make it the public product.

## Addendum: payback analysis (2026-10-25)

Report: `outputs/2026-10-25_payback-analysis.md`; model `outputs/2026-10-25_alternatives-discovery/payback_model.py`.

15. **No quantum hardware company is profitable; returns come from valuation and grants.** IonQ USD 130 M revenue / USD 510 M loss (2025); Quantinuum USD 31 M / USD 193 M loss, IPO ~USD 15 B (June 2026); IQM USD 1.8 B and Pasqal USD 2.0 B on EUR 15–30 M revenue. Deal market: 39–54 disclosed deals/year, median ~USD 10 M; EuroHPC EUR 5–33 M per system; Magne (50 logical qubits) EUR 80 M.
    - **Confidence:** Medium (reported figures, fact-check stage did not run).
16. **Model result:** operating payback only in the bull case (2033) with a sovereign anchor; base case (2–4 systems/yr at EUR 25 M) pays back ~2036 operationally but ~8× peak funding at a 6× revenue exit in 2034; lean case never. Non-dilutive funding (QuantumDiamonds: EUR 76 M EU Chips Act grants of EUR 91 M, July 2026) is the largest lever on equity return.
17. **Rule:** when a workflow's agents die on network errors, their transcripts still hold the search results; salvage before re-running (saved ~15 min and 500k tokens here).

## Addendum: parallelising FeMoCo on a wide, slow machine (2026-10-25)

Report: `outputs/2026-10-25_alternatives-discovery.md` §12.

18. **Qubit abundance buys clock speed, not just capacity.** Time-optimal lattice surgery (Fowler 2012; Litinski 2019) makes a logical layer take one reaction time (= one readout round for us) instead of 2d rounds, at ~d× cells: ~30× on every runtime computed this session. Ancilla-heavy block encodings cut depth per walk step 3–10×. Gap-limited early-FT algorithms (Wang et al. 2023, depth O(1/Δ) not O(1/ε)) turn precision into independent short runs that our parallel regions execute side by side.
    - FeMoCo (Reiher model): 110 d → ~2 h (60 µs rounds) / 1,840 d → ~1.2 d (1 ms rounds) with all three, on ~7×10⁸ cells (0.29 mm², ~290 W of light). Li model ~5× longer.
    - **Limits:** the effective spectral gap Δ (unknown for FeMoCo; if ≤ ε lever C gives nothing), the initial-state overlap γ², and a ~1 kW laser budget (~1 mm², 2.5×10⁹ cells).
    - **Confidence:** Medium; λ values (306 / 1,201 Ha) and the ~d× overhead are recalled, verify.
19. **Rule:** never quote a logical-layer time as "2d rounds" for a qubit-rich platform without stating the time-optimal alternative; the two differ by 2d.

## Addendum: verification of §12 numbers (2026-10-25)

20. **Verified against primary sources:** λ_THC = 306.3 Ha (Reiher) / 1,201.5 Ha (Li), 483,000 inner loops for Reiher (Lee et al. 2021, Tables 4–5); Fowler 2012: time-optimal layer = one measurement time, +15–40 % space-time volume → ~d× qubits by derivation; Litinski 2019 §5: pipelined units, n_u = t_u/t_m + 1, unit prep ~113 🕒; Wang et al. 2023 Thm 1.1: T_max = O(Δ⁻¹ polylog), T_tot = O(η⁻²ε⁻²Δ polylog) → runs ≈ η⁻²(Δ/ε)²; Berry et al. PRX Quantum 6, 020327 (2025): FeMoCo MPS overlap² ≈ 0.9 at bond dimension 4,000, full procedure 7.3×10¹⁰ Toffolis.
    - **Correction:** the fair baseline is ~d rounds per layer (Litinski fast block), so lever A gains ≈ d (15×), not 2d; earlier "2d rounds per layer" tables are ~2× conservative.
    - **Open:** no source gives a lower bound on FeMoCo's effective gap Δ; the low-lying spectrum is dense (candidate states without reliable ordering). Lever C needs a certified Δ — a classical DMRG excited-state job, cheap relative to what it decides.
    - **Confidence:** High on the verified numbers; Medium on the composed runtimes.

## Addendum: pitch, roadmap and use cases (2026-10-25)

Report: `outputs/2026-10-25_pitch-and-roadmap.md` (judge panel: 3 drafts × 3 judges).

21. **Pitch chosen:** fault-tolerant partition for national HPC centres (width sold as multi-tenancy); sovereign as a separate defence deck; sensing dropped as a product. Headline is a stepped claim: month 27 → 200–2,200 stored logical qubits; month 36 → ~22,000 stored / ~1,500 computing; month 42–48 → FeMoCo-class in days on a 10⁸-cell chip.
22. **Corrections from the panel (accepted):** stored vs computing logical qubits differ by d under time-optimal surgery; "50–1,000× slower" holds per round, per layer it is 1.2–50× (standard SC) or 6–1,000× (time-optimal SC); magic-state factories add 3–20× logical-qubit-equivalents for FeMoCo, so "FeMoCo in hours" needs 2–10×10⁹ cells and 0.8–4 kW of light (beyond the ceiling); T₂ requirement scales with pitch: ≥19 ms at 10 nm, ≥154 ms at 20 nm for 10⁻³ gates; experiment 1 must run under flood illumination.
    - **Rules:** never let a headline exceed the roadmap's own cell count; always itemise factories; quote clock ratios per round and per layer; state the T₂ requirement with its pitch.
23. **Open numbers:** cells per logical qubit with 10⁻² measurement error and 90–95 % yield (AlphaQChip re-run); FeMoCo's effective gap (DMRG job).
24. **Quantivex adapted to diamond ("Quantivex-D") = the control-stack half of the moat:** calibration-driven cell selection, adaptive layouts around defects, weighted decoding, per-cell pulse tables, chip-scale Stim simulator, partition scheduler. Gain [N]: 25 % fewer cells when cells are good; 4.6× fewer near threshold (median 3e-3); turns an above-threshold chip (median 5e-3, broad spread) into a working one. Cannot create gates, T₂ or placement. One year with unlimited capital buys the whole software stack and half the physics (Gates 0–1, experiments 4/6 started), not a machine. (pitch doc §8)
25. **Cost of the seven experiments in parallel [A]:** EUR 4–18 M, base ~EUR 10 M, 12–18 months, 8–20 FTE, 3–5 partner labs (outputs/2026-10-25_experiments-cost.md). Direct experiment costs EUR 2.2–6.8 M; owning vs borrowing a 77 K optical setup is EUR 0.6–1.4 M; critical path = implantation/fab generations (E5, E7) and growth runs (E6), not money. Deterministic single-ion implantation today: ~120 nm resolution, ~0.6 % yield (Mainz, arXiv:2101.01979) → 20 nm placement is the largest cost and schedule uncertainty. Run E1/E4 at ≤ 0.5 T first to avoid the Ka-band chain.

## Addendum: IP and the one-year question (2026-10-26)

26. **Prior-art/FTO finding:** Quantum Technologies GmbH (Leipzig, Meijer) holds US 12,299,535 B2 / EP 4004833 B1 / CN 114207631 B (priority 2019) on NV qubits addressed by nanoscale conductors ≤ 20–30 nm away with photoelectron readout through them; Hasselt's 2026 abstract reports NV–NV pairs with driving electrodes and ~0.999 electrical readout. Our dense electrode design overlaps. **Rule:** run an FTO search before designing any device around a published group's stated goal; never publish before filing (EPC no grace period).
27. **One-year RSA:** impossible even with all experiments passing; four fab generations from 10⁵ to 10⁸ cells cannot fit; floor 18–24 months, realistic 36–48. One-year end state: stack finished, physics measured, full-size chip speculatively in fab (DRAM-style redundancy + selection).
    - **Confidence:** High on the floor; Medium on the patent-claim reading (attorney needed).
28. **"Wire-less" ≠ "wireless":** wire-less = no molecular spin wires (direct dipolar coupling), still electrodes for readout/addressing (the Leipzig claim territory). A fully wireless chip (gradient/optical addressing, optical readout) caps at ~10³–10⁴ cells read in parallel because sub-diffraction optical readout is serial. Design-around candidate: far-electrode hybrid, conductors > 30 nm vertical and > 20 nm lateral, Stark gating from 100 nm at ~10 V (~350 kHz), block photocurrent readout. Attorney to confirm. (IP doc §4a)
29. **The Leipzig claims are narrower than their abstracts (read 2026-10-26):** US 12,299,535 claim 1 needs field + *simultaneous counter-field* addressing with conductors ≤30/≤20 nm; EP 4004833 needs *magnetic* near fields and *S/P/O-doped* diamond; EP 4042337 (under XeedQ opposition) needs crossing rf lines above each nuclear spin. Both EPs lapsed in CZ, SK, PL, ES, GB, CH, IE; in force only via unitary effect (18 states) and in the US/CN. **Rules:** read the claims, not the abstract; check validation states before assuming an EP blocks a Czech company; keep rf/microwave global and the crossbar DC-only; no S/P/O doping; no counter-field addressing.
30. **Competitive position (2026-10-26):** no technical moat; positional advantage = architecture + software + 77 K operating point + Czech territory + speed; strategy = system integrator / consortium lead; durable only via measured 77 K results under TSGP IP within 12–18 months. (IP doc §4c)
31. **DiagnostiQS (2026-10-26):** the Czech NV-sensing start-up is Nesládek's own company (with Jelezko, Retzker, Trupke; Spinoffy/Palmont). The readout physics we need has a Czech commercial vehicle; Gate 0's first counterparty is the company, not the university. Field-of-use split (sensing theirs, 77 K computing ours), shared process line, joint grants, investor path. Watch their Hasselt licence scope and Ulm's NV-register work. (IP doc §4d)
32. **QTM paper (2026-10-26):** an on-demand quantum token prepared and measured inside one trusted terminal adds no security over classical challenge–response; the unclonable asset is the single-NV ¹³C hyperfine fingerprint (quantum PUF). A 3–10-qubit NV register is a by-product of experiments 1–3. **Rule:** when a protocol invokes no-cloning, ask who holds the quantum state while the adversary acts; if nobody, the quantum part is decorative.
33. **Israel line (2026-10-26):** keep two decks and two entities; Israel is Horizon-associated but ineligible for EDF/DIANA; transfers of controlled quantum technology from CZ to Israel need an MPO dual-use licence first (technology and software included). Year-1 defence value comes from sensing/authentication artefacts, not the machine.
34. **Handover (2026-10-26):** repository verified fully pushed; main lags because the PR stack (#7–#20) is unmerged by design. Rule: when a collaborator asks "is everything pushed", answer with `git log --branches --not --remotes` and the stack tip, and say which work lives outside the repo.
