# Handover to Octavio: the 77 K NV-centre quantum computer — what we know, what to simulate, how we work

Date: 2026-10-26
From: Juraj (with the AI chief-of-staff setup). To: Octavio E. Hernández Alvarez.
Status: proposal for Juraj's review; nothing has been pushed or sent.

## 0. The decision you are inheriting

TSGP goes for a fault-tolerant quantum computer on NV centres in diamond at liquid-nitrogen
temperature (77 K), permanent magnet, rack-sized, no helium. Two variants: (a) wired — N@C₆₀ chains as
links between NV cells with a noisy-network surface code; (b) wire-less dense — NV cells 10–20 nm
apart, direct dipolar gates, electrode (photoelectric) readout, Stark-gate addressing. (b) is preferred
if seven named experiments pass. The decision was taken on 2026-10-25 (go-plan) and refined on 10-26
(fast-track: a SaxonQ-class single-NV register cooled to 77 K as the first measured result).

Everything we quote is tagged: [M] measured with reference, [N] computed in our models, [A] assumed.
The concept (NV registers linked by spin chains) is prior art: Yao et al., Nat. Commun. 3, 800 (2012).
The moat is engineering: 77 K operation, nanoscale electrode readout, nuclear-memory cells, the
network code, the control stack.

## 1. What has been found (read these, in this order)

| document (project workspace, not in the repo yet) | what it holds |
|---|---|
| `outputs/2026-10-25_ln2-quantum-processor-go-plan.md` | the go decision, design point 77 K / 1 T, bets, gates, §11–13 speed, end state, scalability |
| `outputs/2026-10-25_alternatives-discovery.md` (+ folder with scripts and data) | alternatives per limit; Materials Project host screen (nothing beats diamond; SiC plan B); §10 electrodes; §11 general-FTQC verdict; §12–12a FeMoCo parallelism and its verification |
| `outputs/2026-10-25_crypto-scale-rethink.md` | run-tradeoff architecture (independent runs), chip area, flood illumination, Stark addressing numbers, §10 the seven experiments, §11 compressed schedule |
| `outputs/2026-10-25_pitch-and-roadmap.md` | panel-reviewed pitch, stepped headline, gated roadmap, corrections (stored vs computing qubits, clock ratio, factories, T₂ vs pitch), §8 Quantivex-D, §9 fast-track 77 K register |
| `outputs/2026-10-25_experiments-cost.md` | EUR 4–18 M for the seven experiments; §3a tranche ladder |
| `outputs/2026-10-25_payback-analysis.md`, `2026-10-26_continuous-funding-ladder.md` | market comparables and the funding ladder |
| `outputs/2026-10-26_ip-and-one-year.md` | prior art and FTO (Leipzig patent families, lapsed in CZ/SK), partners, competitive position, DiagnostiQS — **confidential, strategic** |
| `outputs/2026-10-26_qtm-small-register-review.md` | review of Vineet's QTM paper; quantum-PUF reframing |
| `docs/learnings/2026-10-25_alternatives-discovery.md` | the condensed findings (items 1–33) and the rules learned |

**The numbers that matter** [N unless marked]: 450 cells per logical qubit at per-cell error 3×10⁻⁴
(d = 15; to be recomputed with 10⁻² measurement error and 5–10 % dead cells); QEC round 60 µs–1 ms;
time-optimal surgery makes a logical layer one round at ~d× cells; stored vs computing logical qubits
differ by d; 10⁷-cell chip = ~22,000 stored / ~1,500 computing; direct NV–NV gate 1/J with
J = 52 MHz·nm³/r³ (19 µs at 10 nm, 154 µs at 20 nm), so T₂ ≥ 19 ms at 10 nm and ≥ 154 ms at 20 nm
for 10⁻³; Stark shift 0.35 Hz·cm/V along the axis [M, Dolde 2011], ~175 kHz at 1 V across 20 nm;
NV T₁ 10 s at 77 K vs 5.7 ms at 295 K [M-based]; flood laser ~10⁵ W/cm² saturation [A]; FeMoCo
(Reiher model) 2,142 logical qubits, 5.3×10⁹ Toffolis, λ = 306.3 Ha [M, Lee et al. 2021].

**The seven experiments** (crypto rethink §10): (1) nuclear-memory readout at 77 K ≥ 99.2 % under
flood illumination; (2) single-NV electrode readout at 77 K ≥ 0.99, shot ≤ 60–300 µs, charge-stable
under flood and bias; (3) two NVs ≤ 20 nm read separately; (4) two-NV gate ≤ 10⁻³ at ≤ 20 nm;
(5) 3×3–5×5 always-on lattice at ≤ 10⁻³; (6) T₂ ≥ 20 ms at ≤ 10 nm pitch or ≥ 150 ms at 20 nm for NVs
20–40 nm below electrodes; (7) ordered 20 nm array with ≥ 90–95 % working cells.

## 2. Your focus: what we can simulate or deliver before any lab result

Prioritised; each is one PR with a script, tests, results JSON, figures and a README with a
second-opinion section. Model-first, then measured parameters as they arrive.

| # | deliverable | why it is first | inputs you already have |
|---|---|---|---|
| S1 | **Corrected cell budget**: cells per logical qubit vs per-cell gate error, with measurement error 10⁻² and 5–10 % missing cells (defect-tolerant surface-code layouts) | replaces the "450 cells" headline the panel flagged | `alphaqchip.qec`, PR #19 `class_c_opt`, Stim + PyMatching |
| S2 | **Chip-scale simulator with selection** (the Quantivex-D core): heterogeneous cell errors, calibration-driven cell selection, defect-adaptive patches, weighted decoding; gain curves vs median error and spread | turns the selection argument into a tool; reusable on partner data | `outputs/2026-10-24_patch-selection-ibm-kingston/rep_code_patch.py` (prototype), the selection table in pitch doc §8 |
| S3 | **77 K cell model and experiment thresholds**: nuclear-memory leakage during readout at 0.5 T and 1 T, A⊥ optimisation, round time vs electrode shot time and SNR; emit the pass/fail numbers for experiments 1–3 | makes the experiments quantitative for the partners | PR #19 `scripts/nearrt_ladder.py`, `arch/hybrid`, the leak law c·N·(A⊥/γB)² |
| S4 | **Dense-lattice gate model**: dipolar coupling at 5–20 nm, always-on next-nearest crosstalk (J/2.8, J/8), decoupling sequences, error vs T₂ and pitch; the physics case for experiments 4–6 | the three no-precedent experiments need a model to design against | `wire_and_coupling_scan.py`, Dolde 2013/2014 pair fidelities as calibration |
| S5 | **Time-optimal surgery resource model**: cells × time for a given circuit at our round time; factory sizing (cultivation); decoder throughput (patches per second, GB/s) | converts the FeMoCo and run-tradeoff numbers into a tracked model with assumptions exposed | `crypto_rethink_scan.py`, Fowler 2012, Litinski 2019 |
| S6 | **Early-system product model**: 10⁵–10⁷-cell chip → stored and computing logical qubits, partition scheduler, throughput for spin-model simulation and batch chemistry | the month-27 "early system" is the first sale; buyers will ask for this | S1 + S5 |
| S7 | **Evidence registry extension**: add this week's numbers to `claims.yaml` with tags; verify the recalled literature values (Ekerå–Håstad per-run counts, Regev, Litinski ECC, surface-code defect thresholds) | the registry is how we keep ourselves honest | `docs/experimental_gate0`, the registry tooling on #17 |
| S8 | **Fast-track milestone model**: what a single-NV register at 77 K should show (T₁, T₂ with DD, nuclear memory times, readout fidelity vs repetitions) and what a one-cell logical qubit at 77 K needs (Abobeih 2022 as the template, with repetitive or electrode readout) | the first measured results of the company; the model defines "pass" | PR #19 cell model, Bar-Gill 2013, Neumann 2010 |

Not your job: partner contact (DiagnostiQS, Hasselt, Leipzig, Israel), IP filings, fundraising
documents. Do not publish or post anything from these documents; the EPC has no grace period and
several items are under FTO review.

## 3. Answers to Octavio's three questions

**Q1. Is everything pushed?** Yes. Checked on 2026-10-26: no local commits exist that are not on
`origin`. `origin/main` stops at the merge of PR #6 (9 October) *by design*: PRs #7–#20 are a stacked
chain (each based on the previous one) and nothing merges without Juraj's explicit per-PR approval.
The tip of the stack is `rt-ququart` (PR #20, pushed 20 October). Where things live:
`docs/near_rt` on `near-rt-architectures` (#19), `docs/rt_ququart` on `rt-ququart` (#20),
`docs/experimental_gate0` and the claims registry from `experimental-gate0` (#17) onward. The work of
24–26 October is **not in the repository**: it is analysis in the project workspace (the files in
section 1 plus `docs/plans` and `docs/learnings`). Proposal: a branch `handover-2026-10-26` from
`rt-ququart` carrying `docs/handover_2026-10-26/` with the technical documents and the three scripts
(`wire_and_coupling_scan.py`, `crypto_rethink_scan.py`, `payback_model.py`, `experiments_cost.py`,
`mp_host_screen.py`, `lit_sweep.py` and their JSON), opened as PR #21; the strategic documents (IP,
partners, Israel, funding) shared outside the repository. To be pushed on Juraj's approval.

**Q2. Workflow.** Work in the shared private repository (`tkacju/alphaqchip`), not a fork. Branch
from the stack tip (`rt-ququart`) or from `handover-2026-10-26` once it exists; one PR per
deliverable; stacked PRs base on the previous one. Conventions used so far: `docs/<topic>/README.md`
with method, [M]/[N]/[A] tags and a second-opinion section; `scripts/<topic>_*.py` writing
`results/<topic>/*.json` and figures; tests under `tests/`; commit messages "topic: what changed";
secrets only from the environment (`MP_API_KEY`), never in code, logs or PR text (a 2026-10-04 lesson).
Merges only on explicit approval from Juraj, per PR; no auto-merge.

**Q3. The AI project setup.** The project runs as a Claude Code "chief of staff":
- `CLAUDE.md` at the project root (mirrored in `AGENTS.md` for other assistants) holds the rules:
  plan first for anything with 3+ steps (`docs/plans/YYYY-MM-DD_<topic>.md`, updated afterwards
  with what actually happened); an automatic second-opinion pass on every significant output
  (rigour / viability / risk, each scored, 2–3 challenges, revise if any is Low); learnings captured
  in `docs/learnings/`; verify before done (run code and show output, cite numbers); domain rules;
  startup rules (reversibility tags, lean path, fundraising lens); output formats; a
  self-maintained "Lessons Learned" section.
- `skills/` (five Markdown skills: research-deep-dive, second-opinion, quantum-architect,
  startup-scaling, investor-prep) are invoked as slash commands.
- `docs/plans/` and `docs/learnings/` are the institutional memory; the assistant reads them before
  each task. There is also a private per-machine memory directory used by Claude Code; its content is
  personal to Juraj's setup and is not shared — anything durable is written into `docs/learnings/`.
- No project-level `.claude/` settings, hooks or subagents exist; the only `.claude` directory in the
  workspace belongs to the TSGP website. Tools are the standard Claude Code set plus user-level MCP
  servers (GitHub through `gh`, a browser, documents); nothing project-specific is required.
  Separate user-level skills (NDA, internship, ticketing) are Juraj's.
- In practice: a task starts with a plan file; execution produces scripts, tests, results and docs;
  the output ends with the second-opinion table; a PR is opened with evidence tags; Juraj reviews;
  merge only on his explicit approval. The AlphaQChip evidence registry (`claims.yaml`, rendered on
  #17/#20) is the ledger for every quantitative claim.
To replicate: clone the repository and the project workspace documents, run Claude Code in the
workspace root so it reads `CLAUDE.md`, copy `skills/`, and keep your own memory.

## 4. Onboarding checklist

1. Clone; `python -m venv .venv && pip install -e .` (Python ≥ 3.11); run `pytest` (the stack tip
   has ~636 tests).
2. Read `docs/near_rt/README.md` (#19), `docs/rt_ququart` (#20), `docs/experimental_gate0` (#17), then
   section 1 above.
3. If you touch the host screen, set `MP_API_KEY` in your shell environment from your own Materials
   Project account (the client reads it from the environment; never put it in code, logs or docs).
4. First PR: S1 (corrected cell budget). It is self-contained and unblocks S2, S5 and S6.

## 5. Second opinion on this handover

| dimension | confidence | reason |
|---|---|---|
| technical rigour | Medium-High | repository state verified by command; the deliverables map one-to-one onto open numbers flagged by the review panel |
| business viability | Medium | the simulation work is the part of the moat that can start today; it must not become a substitute for the experiments |
| risk / blind spots | Medium | confidentiality: the strategic documents must stay outside the repository; Octavio needs the NDA and the export-control brief before the Israel or partner material is shared |
