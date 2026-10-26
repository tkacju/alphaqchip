# Cost of running the seven deciding experiments in parallel

Date: 2026-10-25
Question (user): how much would all seven experiments cost, run in parallel?
Model: `outputs/2026-10-25_alternatives-discovery/experiments_cost.py` (+ `.json`, `.log`).
Every figure is an order-of-magnitude estimate [A], built bottom-up from typical European lab costs; two
anchors are public (Element Six standard quantum-grade plates list at USD 565–1,900; isotopically enriched
plates are quote-based and assumed at EUR 10–30 k each). No quotes have been requested.

## Three-line summary

1. **EUR 4–18 M, base case about EUR 10 M, over 12–18 months of wall-clock**, with 8–20 people and
   3–5 partner labs. That is the price of converting the whole pitch from modelled to measured.
2. The direct experiment costs are EUR 2.2–6.8 M; the rest is shared infrastructure (EUR 0.4–3.8 M,
   mostly whether we own a 77 K optical setup or borrow the partners'), the team (EUR 0.7–2.7 M) and
   contingency. The three no-precedent experiments (4, 5, 6) and the placement process (7) take 60 % of
   the direct money because they need repeated growth, implantation and fabrication cycles.
3. The critical path is not money: experiments 5 and 7 need 4–6 implantation/fab generations of 2–3
   months, and experiment 6 needs 4–6 diamond growth runs of 2–4 months. Deterministic single-ion
   implantation today reaches ~120 nm lateral resolution with ~0.6 % NV yield [M, Mainz Paul-trap
   source, arXiv:2101.01979]; nobody places NVs on a 20 nm grid yet, so experiments 5 and 7 are also
   the largest cost uncertainty.

## 1. Cost table (EUR thousands)

| item | lean | base | high |
|---|---|---|---|
| E1 nuclear-memory readout at 77 K, under flood illumination | 130 | 260 | 450 |
| E2 electrode readout of a single NV at 77 K (Nesládek contract research, cryostat with feedthroughs, low-noise electronics, electrode fab iterations) | 510 | 800 | 1,270 |
| E3 two NVs ≤ 20 nm apart read separately (pair implantation, 20–40 nm electrodes, nanoscale metrology) | 290 | 560 | 950 |
| E4 two-NV gate at ≤ 20 nm with error ≤ 10⁻³ (pairs, control electronics, benchmarking time) | 290 | 570 | 900 |
| E5 3×3–5×5 always-on lattice at ≤ 10⁻³ (implantation campaigns, fab, measurement) | 400 | 800 | 1,300 |
| E6 T₂ ≥ 20–150 ms of NVs 20–40 nm below electrodes (δ-doped growth runs, surface processing, measurement) | 270 | 550 | 850 |
| E7 ordered 20 nm array with ≥ 90–95 % working cells (process development, fab, yield statistics) | 330 | 650 | 1,100 |
| **direct experiment costs** | **2,220** | **4,190** | **6,820** |
| 77 K optical setups (cryostat, confocal, SPADs, 1 T Halbach): none / one / two | 0 | 600 | 1,400 |
| microwave chain (≤ 0.5 T, X/Ku band first; Ka band needed for 1 T) | 80 | 150 | 300 |
| cleanroom and e-beam access contracts (CEITEC and partners) | 100 | 200 | 350 |
| control electronics, FPGA, software infrastructure (shared with Quantivex-D) | 100 | 250 | 400 |
| lab fit-out and space | 0 | 200 | 500 |
| ¹²C-enriched diamond pool (15–30 plates, quote-based) | 150 | 400 | 800 |
| team: 8 / 14 / 20 FTE for 12 / 15 / 18 months at EUR 90 k loaded | 720 | 1,575 | 2,700 |
| project management, legal, IP agreement, export counsel | 100 | 250 | 400 |
| subtotal | 3,470 | 7,815 | 13,670 |
| contingency 20 / 25 / 30 % | 694 | 1,954 | 4,101 |
| **total** | **4,164** | **9,769** | **17,771** |

Scenario definitions: **lean** = partner labs own the setups, minimal redundancy, 12 months; **base** = one
own 77 K optical setup plus three partner labs, 15 months; **high** = two own setups, a second independent
team on experiments 4–6, five labs, 18 months.

## 2. What drives the cost, and what saves it

- **Owning versus borrowing.** The partners (Nesládek at Hasselt/CTU Kladno; NV groups with cryogenic
  confocals) already own what experiments 1, 2 and 4 need. Borrowing saves EUR 0.6–1.4 M and 3–6 months.
- **Field.** The design point is 1 T, where NV transitions sit at 25–31 GHz (Ka band): an unusual and
  expensive microwave chain for an NV lab. Run experiments 1 and 4 at ≤ 0.5 T first (X/Ku band); the
  leakage law changes by the field ratio squared and can be extrapolated.
- **Samples are the recurring cost.** Experiments 3–7 each need several implantation and fabrication
  generations; share sample batches between 3/4 and 5/7, and buy diamond for all seven at once.
- **Placement is the uncertainty.** If 20 nm placement needs a deterministic implanter that does not yet
  exist at that resolution, experiments 5 and 7 can double in cost and time; the fallback is sparse
  placement with Quantivex-D selection (pitch doc §8), which is cheaper to test first.
- **Grants.** EU Chips Act pilot-line access, national quantum programmes and Horizon calls can cover
  30–50 % of this budget (QuantumDiamonds precedent); the equity need is then EUR 2–9 M.
- **Optional hedge:** the wired-path EPR week on N@C₆₀ (EUR 10–20 k) keeps variant (a) alive for
  almost nothing.

## 3. Fit with the roadmap

The seven experiments are Gates 0–2 of the pitch roadmap minus the first d = 3 logical memory and the
10⁵-cell scale-up. Their EUR 4–18 M sits inside the roadmap's pre-seed (0.5–1.5 M) + seed (4–10 M) + the
first part of the Series A (20–40 M, sized to Gate 2). The investor judge's figure for Gates 0–1 was
EUR 5–10 M; the base case here agrees once experiments 4–7 are started in parallel from month 3.

## 3a. What each tranche buys (user question, 2026-10-26: "so we need EUR 1 M for the first experiments?")

EUR 1 M buys the readout half, not the architecture test. The ladder, lean case, partners' setups:

| tranche | experiments | cost (EUR) | months | what you know afterwards |
|---|---|---|---|---|
| Gate 0 | NDA + offer to DiagnostiQS, ARES lookup, FTO opinion, IP term sheet, DMRG gap job, AlphaQChip re-run (measurement error, yield), diamond ordered | 0.05–0.2 M | 0–3 | whether the partnership and the IP path exist; the corrected cell budget |
| **readout package** | E1 + E2 on DiagnostiQS's platform at 77 K (+ E3 if their pairs are available) | **0.5–1 M** | 6–9 | whether 77 K electrode readout works: necessary, not decisive (room-temperature demos exist, so a positive result is likely and investors will discount it) |
| **decisive package** | **E2 + E4 + E6**: readout at 77 K, two-NV gate ≤ 10⁻³ at ≤ 20 nm, T₂ of NVs under electrodes | **~2 M** (direct 1.1 M + borrowed setups 0.2 M + 3–4 FTE 0.3 M + contingency) | 9–12 | whether the dense wire-less architecture exists at all: this is the slope investors asked for |
| all seven, lean | E1–E7 with 3 partner labs | 4–6 M | 12–15 | the whole physics case measured |
| all seven, base | + one own 77 K setup, 14 FTE | ~10 M | 15 | same, with redundancy and a lab of our own |

Reading: if the money is tight, buy information, not comfort. E4 and E6 are the experiments with no
precedent and they decide the company; E1–E2 are the ones most likely to succeed and least likely to
move an investor. The right EUR 2 M package is E2 + E4 + E6, with E1 added if the readout partner runs
it anyway. Grants (TA ČR, national quantum programme, Chips Act pilot-line access) can cover a third to
a half, so the equity need for the decisive package is EUR 1–1.5 M.

## 4. Second opinion

| dimension | confidence | reason |
|---|---|---|
| technical rigour | Medium-Low | bottom-up from typical costs, no quotes; the isotopically enriched diamond price and the implantation campaigns are the least certain lines |
| business viability | Medium | the total is within one seed round; borrowing setups makes the lean case realistic |
| risk / blind spots | Medium | the schedule risk (growth and fab cycles) dominates the cost risk; a 20 nm placement process may not exist at any price in 18 months |

Decision: [Reversible]. Lean path: experiments 1–2 with partners (EUR 0.5–1 M) while the quotes for the
rest are collected. Fundraising lens: "EUR 10 M and 15 months convert every number in the pitch from
modelled to measured" is a cleaner ask than any machine.
