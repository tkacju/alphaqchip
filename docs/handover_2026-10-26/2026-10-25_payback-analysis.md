# Would the programme pay back? Payback analysis for the 77 K diamond platform

Date: 2026-10-25
Question (user): if every experiment passes and the machine is buildable, does a EUR 60–150 M
programme (compressed plan, `outputs/2026-10-25_crypto-scale-rethink.md` §11) return the money?
Model and inputs: `outputs/2026-10-25_alternatives-discovery/payback_model.py` (+ `.json`, `.log`).
Market research: a four-researcher workflow (procurement, comparables, markets, adjacent
products; ~240 searches) whose final reports were lost to a network failure; the figures below were
salvaged from the researchers' search results and spot-checked by hand where two sources agreed.
The adversarial fact-check stage did not run. Treat every figure as "reported", not "verified".

Scope: revenue is modelled only from legitimate markets (system sales to governments, HPC centres
and enterprises; hosted access; sensing; quantum-memory nodes; government R&D contracts).

## Three-line summary

1. **Operating profit alone does not return the money within ten years except in the bull case.**
   Lean: never (10-year NPV −EUR 111 M). Base (2–4 systems a year at EUR 25 M): cumulative cash
   turns positive only in ~2036. Bull (sovereign anchor programme, 6–10 systems a year at
   EUR 40 M): payback 2033, 10-year NPV +EUR 152 M.
2. **The realistic return path is equity value plus non-dilutive money, as for every peer.** No
   quantum hardware company is profitable (IonQ: USD 130 M revenue, USD 510 M net loss in 2025;
   Quantinuum: USD 31 M revenue, USD 193 M loss), yet the market valued IQM at USD 1.8 B and
   Pasqal at USD 2.0 B on EUR 15–30 M of revenue, and Quantinuum at ~USD 15 B at its June 2026
   IPO. A working fault-tolerant 77 K machine would be a stronger asset than any of these. In the
   base case a 6× revenue exit in 2034 is ~EUR 0.9 B, about 8× peak funding.
3. **Europe funds diamond platforms with grants**: QuantumDiamonds raised EUR 91 M in July 2026 of
   which EUR 76 M were EU Chips Act grants. If 30–50 % of our programme is non-dilutive, the equity
   case improves by that factor. Decisive assumptions: a EUR 25 M+ price holds against IBM,
   Quantinuum and Atom Computing machines arriving 2029–2030; we win 2–4 of ~50–100 deals a year;
   opex stays at EUR 40–60 M (IonQ spends > USD 300 M a year on R&D).

## 1. What the market pays today (reported figures)

| item | figure | source |
|---|---|---|
| disclosed quantum-computer deals | 204 deals 2013–early 2026; 144 outright sales; median ~USD 10 M; 54 deals in 2024, 39 in 2025, 12 in Q1 2026 | The Quantum Insider tally |
| vendor averages | IQM ~USD 14 M (25 deals); IBM ~USD 66 M (12 deals, USD 732 M tracked) | same |
| EuroHPC systems | EUR 5 M (VLQ, Ostrava, 24 qubits, 2025); EUR 8.5–13 M (Spain, France, Italy); EUR 25 M (Euro-Q-Exa); EUR 33 M (LUMI-IQ, 2027) | EuroHPC JU, IT4Innovations, CSC |
| first "Level 2" machine | QuNorth "Magne" (Microsoft + Atom Computing, 50 logical qubits): EUR 80 M (EIFO + Novo Nordisk Foundation, 2025) | QuNorth announcement |
| room-temperature diamond systems | Quantum Brilliance portable systems reportedly < USD 500 k; deployments at Pawsey, ORNL, Fraunhofer; ~USD 58 M raised | The Quantum Insider (price unverified) |
| UK testbeds | GBP 30 M for 7 systems (GBP 2–7 M each) | NQCC / Innovate UK |
| German programme | DLR QCI EUR 740 M; EUR 208.5 M for five ion-trap projects | DLR |
| US top end | DARPA QBI: Stage A USD 1 M, B USD 15 M, C up to USD 300 M per company (6 companies in C) | DARPA |
| defence (EU) | EDF EUR 7.3 B 2021–27; quantum topics at the EUR 14 M grant scale | EC |

Reading: a differentiated fault-tolerant machine priced at **EUR 25–40 M** sits between
Euro-Q-Exa and Magne. Nothing in the tenders found rewards "no helium" explicitly; TCO-based
procurement (as in the LBNL HPC guide) is where the 77 K advantage (watts and nitrogen versus
5–26 kW plus helium-3 per dilution refrigerator) would count.

## 2. What peers earn and what they are worth (reported, 2025–2026)

| company | 2025 revenue | 2025 loss | value |
|---|---|---|---|
| IonQ | USD 130 M (2026 guidance USD 280–290 M) | USD 510 M net loss | USD 3.3 B cash; listed |
| Quantinuum | USD 30.9 M (bookings USD 79.3 M) | USD 192.6 M | IPO June 2026 at ~USD 15 B; later marks well below |
| IQM | EUR 30.6 M system sales | – | SPAC, USD 1.8 B pre-money (closed July 2026) |
| Pasqal | EUR 16.5 M (EUR 7.5 M QPU sales) | – | SPAC, USD 2.0 B pre-money (2026) |
| D-Wave | USD 24.6 M | – | listed; bookings down 22 % |
| Rigetti | USD 7.1 M | USD 216 M GAAP | listed; USD 590 M cash |
| PsiQuantum | – | – | USD 7 B (Sep 2025) → USD 10.5 B (May 2026); a secondary mark of USD 4.8 B (Oct 2026) conflicts |
| QuantumDiamonds (diamond sensing, DE) | – | – | EUR 91 M raised July 2026, EUR 76 M EU Chips Act grants |
| Qnami (NV sensing, CH) | – | – | acquired by Quantum Design International, May 2026, undisclosed |

Venture money into quantum in 2025: USD 3.9–4.9 B (PitchBook, QED-C). Markets: quantum computing
revenue > USD 1 B in 2025, USD 4.4 B by 2028, USD 43–71 B by 2035 conditional on roadmaps
(McKinsey 2026); sensing USD 470 M (2025) → USD 1.1 B (2028) (QED-C), USD 7–10 B by 2035
(McKinsey 2025); Bosch sees mid-single-digit EUR billions a year for medical and mobility sensing
by the mid-2030s; quantum networking ~USD 1 B (2026) → ~USD 3.8 B (2030).

## 3. The model

Ten-year cash view from 2027 [A]; gross margin 50 % on systems, 70 % hosted/licensing, 40 %
sensors, 20 % on government contracts; discount rate 15 %; exit at a revenue multiple far below
today's peers (4–8× against 50–500× trailing for listed peers).

| scenario | programme | systems/yr by 2033 | price | peak cash need | operating payback | 10-y NPV (operating) | 2034 revenue | exit value 2034 | exit ÷ peak funding |
|---|---|---|---|---|---|---|---|---|---|
| lean (sensors + memories) | EUR 60 M / 4 y | 2 | EUR 12 M | EUR 164 M | never | −EUR 111 M | EUR 49 M | EUR 0.2 B (4×) | 1.2× |
| base | EUR 100 M / 3 y | 4 | EUR 25 M | EUR 115 M | 2036 | −EUR 55 M | EUR 155 M | EUR 0.9 B (6×) | 8.1× |
| bull (sovereign anchor) | EUR 150 M / 3 y | 8–10 | EUR 40 M | EUR 141 M | 2033 | +EUR 152 M | EUR 495 M | EUR 4.0 B (8×) | 28× |

Readings:
- **The lean case is a trap.** Sensors and a few cheap systems cannot carry a EUR 30 M/year
  operating company; it ends as an acquisition at roughly the money in (Qnami's fate, price
  undisclosed).
- **The base case is the industry's normal shape**: ten years to operating payback, returns
  through valuation. It needs 2–4 system sales a year out of a market that closed 39–54 deals a
  year in 2024–2025 and should be larger by 2030: a 3–8 % share, plausible for a differentiated
  machine, not guaranteed.
- **The bull case needs an anchor**: a sovereign or defence programme of DARPA-QBI scale
  (USD 300 M ceiling) or a QuNorth-style consortium (EUR 80 M). Europe has paid EUR 25–80 M per
  machine; a USD 300 M-class contract exists only in the US so far.

## 4. The assumptions that decide it (if wrong, the case fails)

1. **Price.** EUR 25 M+ per machine assumes buyers value "fault-tolerant, no helium, rack-sized"
   while IBM (Starling, ~200 logical qubits planned 2029 [recalled]), Quantinuum, Atom Computing
   and others deliver logical qubits in the same window. If the market treats us as one more
   vendor, price falls to the IQM/EuroHPC band (EUR 5–15 M) and the base case becomes the lean one.
2. **Volume.** 2–4 systems a year from year 4. Government buyers are slow (LUMI-IQ: contract 2025,
   installation 2027); first deliveries slip a year easily.
3. **Opex discipline.** EUR 40–60 M a year for a 150–250 person company. Peers spend 3–8× that,
   which is why none is profitable.
4. **Non-dilutive share.** The equity return scales with it: EUR 76 M of EU Chips Act grants went
   to one German diamond company in 2026. We are Czech/Slovak; EU instruments are available,
   national ones are smaller.
5. **Technical success is assumed throughout.** Every number above is conditional on all seven
   experiments passing (crypto rethink §10); the probability of that is Low (no precedent for
   items 4–6).

## 5. Second opinion

| dimension | confidence | reason |
|---|---|---|
| technical rigour | Medium-Low | the model is first-order; margins and opex are assumptions; the market figures are salvaged search results, spot-checked but not adversarially verified |
| business viability | Medium | the base case matches how every peer has actually returned money (valuation, grants, patient capital); the operating-profit case needs an anchor contract |
| risk / blind spots | Medium | pricing power against 2029–2030 competitors is the largest unknown; public quantum marks fell 30–40 % after listing in 2026, so exit multiples are unstable |

Three challenges: (1) the fact-check stage never ran, so one wrong figure (e.g. the Magne price or
the IQM average) could shift the pricing band; (2) the model gives no probability to technical
failure, which is the dominant risk; (3) a Czech/Slovak company's access to US-scale government
contracts is unproven.

## 6. Recommendation

**Yes, the money can come back, but not from operating profit before the early 2030s and not
without three structural choices**, each [Reversible] now and [Hard to Reverse] once the company
is shaped:
1. Fund 30–50 % of the programme non-dilutively (EU Chips Act, EuroHPC, national programmes),
   following the QuantumDiamonds pattern. This is the single largest lever on the equity return.
2. Secure one anchor customer or programme before the first machine exists (QuNorth-style
   consortium or a national security agency), because the bull case is the only one that pays
   back operationally.
3. Build the sensing line early as the cash cushion and as the proof that the diamond platform
   ships; Bosch and Element Six have validated the market.

Lean path: pursue only (1) and (3) now; they cost grant-writing time and a sensing prototype.
Fundraising lens: the honest pitch is "the industry returns money through valuation and
sovereign programmes; here is why a helium-free fault-tolerant machine earns a premium, and here
is the grant stack that halves the equity needed". Not "profitable by 2032".

Confidence in the recommendation: Medium, conditional on technical success.

## Sources (reported figures; verify before external use)

- IonQ FY2025 results, 25 Feb 2026 — [ionq.com](https://ionq.com/news/ionq-announces-fourth-quarter-and-full-year-2025-financial-results)
- The Quantum Insider, "How many quantum computers have been sold?" — [thequantuminsider.com](https://thequantuminsider.com/how-many-quantum-computers-have-been-sold/)
- IQM FY2025 filings (Form 424B3 / F-1/A) — [sec.gov](https://www.sec.gov/Archives/edgar/data/0002113060/000119312526368699/d36013d424b3.htm)
- McKinsey Quantum Technology Monitor 2026 — [mckinsey.com](https://www.mckinsey.com/capabilities/mckinsey-technology/our-insights/mckinsey-quantum-technology-monitor-2026-a-commercial-tipping-point)
- Quantinuum IPO coverage, May–June 2026 — [Yahoo Finance/Reuters](https://finance.yahoo.com/markets/stocks/articles/quantinuum-ipo-targets-12-7b-162055146.html)
- DARPA QBI programme page — [darpa.mil](https://www.darpa.mil/news/2026/four-more-teams-enter-quantum-benchmarking-initiative-final-stage)
- Quantum Brilliance Series A — [Yole Group](https://www.yolegroup.com/industry-news/quantum-brilliance-raises-20-million-in-series-a-funding-round/)
- Dilution-refrigerator power: Google supremacy supplementary material (26 kW worst case) — [arXiv:1910.11333](https://arxiv.org/pdf/1910.11333)
- PQC market — [MarketsandMarkets](https://www.prnewswire.com/news-releases/post-quantum-cryptography-pqc-market-worth-2-84-billion-by-2030--marketsandmarkets-302572135.html); Global Risk Institute quantum threat timeline 2025.
- EuroHPC, DLR, NQCC, Pasqal, D-Wave, Rigetti, PsiQuantum, QuantumDiamonds, Bosch Quantum Sensing figures: from the salvaged research digest (`scratchpad/salvage_digest.txt`), each traceable to a search result; URLs to be re-collected in the verification pass.
