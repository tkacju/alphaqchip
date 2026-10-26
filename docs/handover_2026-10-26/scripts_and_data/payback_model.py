"""Payback model for the 77 K diamond fault-tolerant platform (2026-10-25).

Question: if every experiment passes and the machine is buildable (compressed plan, section 11 of
outputs/2026-10-25_crypto-scale-rethink.md), does a EUR 60-150 M programme return the money?

Revenue is modelled only from legitimate markets: on-premise system sales to governments, HPC
centres and enterprises; hosted access; sensing products; quantum-memory/network nodes;
government R&D contracts. Nothing is modelled for cryptographic use.

Inputs with sources (collected 2026-10-25; [A] = our assumption):
- Disclosed quantum-computer deals: 204 deals 2013-early 2026, 144 outright sales, median ~USD 10 M,
  IQM average ~USD 14 M, IBM average ~USD 66 M; 54 deals in 2024, 39 in 2025, 12 in Q1 2026
  (The Quantum Insider tally).
- EuroHPC system prices: EUR 5 M (VLQ Ostrava, 24 qubits), EUR 8.5-13 M (Spain, France, Italy),
  EUR 25 M (Euro-Q-Exa), EUR 33 M (LUMI-IQ, 2027); QuNorth "Magne" (Microsoft + Atom Computing,
  50 logical qubits) EUR 80 M.
- Vendor revenue 2025: IonQ USD 130 M (net loss USD 510 M; 2026 guidance USD 280-290 M);
  Quantinuum USD 30.9 M (loss USD 192.6 M; bookings USD 79.3 M); IQM EUR 30.6 M system sales;
  Pasqal EUR 16.5 M; D-Wave USD 24.6 M; Rigetti USD 7.1 M. None profitable.
- Valuations 2026: Quantinuum IPO ~USD 15 B (June 2026; later trading well below); IQM SPAC
  USD 1.8 B pre-money; Pasqal SPAC USD 2.0 B pre-money; PsiQuantum USD 7-10.5 B (secondary marks
  lower). Revenue multiples of listed peers: ~50-500x trailing revenue.
- Markets: quantum computing revenue > USD 1 B in 2025, USD 4.4 B by 2028 (McKinsey 2026);
  QC USD 43-71 B by 2035 conditional on roadmaps (McKinsey 2026); sensing USD 470 M (2025) ->
  USD 1.1 B (2028) (QED-C); Bosch: mid-single-digit EUR billions/year for medical + mobility
  sensing by the mid-2030s; quantum networking ~USD 1 B (2026) -> ~USD 3.8 B (2030).
- Government money: DARPA QBI Stage C up to USD 300 M per company; DLR QCI EUR 740 M;
  NQCC testbeds GBP 30 M for 7 systems; EDF EUR 7.3 B 2021-27 (quantum topics ~EUR 14 M).
- Operating cost: dilution-refrigerator systems draw 5-26 kW plus helium-3; the 77 K system
  draws watts and boils 0.02-0.7 L/h of nitrogen (section 3 of the crypto rethink).

Model [A]: a 10-year cash view from programme start (year 0 = 2027). Programme spend per section 11.
First saleable system at month 36-48. Prices and volumes per scenario. Gross margin 50 % on systems
(D-Wave reported a high-margin system sale; hardware vendors typically 40-60 %), 70 % on hosted
access and licensing, 40 % on sensors. Opex of the operating company after the programme:
EUR 25-60 M/year. Discount rate 15 % (deep-tech venture). Exit value = revenue multiple x year-7
revenue, with multiples far below today's peers.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

OUT = Path(sys.argv[1])
YEARS = list(range(0, 10))  # 2027 .. 2036
R = 0.15

SCENARIOS = {
    "lean (sensors + memories, 1-2 systems/yr)": {
        "programme": [25, 30, 25, 10, 0, 0, 0, 0, 0, 0],  # EUR M, 60 M over 4 years
        "opex": [0, 0, 0, 15, 25, 28, 30, 32, 34, 36],
        "systems": [0, 0, 0, 0, 1, 1, 2, 2, 2, 2],
        "price": 12.0,  # EUR M, EuroHPC-class
        "hosted": [0, 0, 0, 0, 2, 4, 6, 8, 10, 12],
        "sensors": [0, 0, 1, 2, 4, 6, 9, 12, 15, 18],
        "gov_contracts": [3, 5, 5, 5, 5, 5, 5, 5, 5, 5],
        "exit_multiple": 4,
    },
    "base (2-4 systems/yr at EUR 25 M)": {
        "programme": [30, 40, 30, 0, 0, 0, 0, 0, 0, 0],  # 100 M over 3 years
        "opex": [0, 0, 5, 30, 40, 45, 50, 55, 60, 60],
        "systems": [0, 0, 0, 1, 2, 3, 4, 4, 5, 5],
        "price": 25.0,
        "hosted": [0, 0, 0, 2, 5, 10, 15, 20, 25, 30],
        "sensors": [0, 0, 2, 4, 8, 12, 16, 20, 24, 28],
        "gov_contracts": [5, 10, 15, 15, 15, 15, 15, 15, 15, 15],
        "exit_multiple": 6,
    },
    "bull (sovereign programme, 6-10 systems/yr at EUR 40 M)": {
        "programme": [40, 60, 50, 0, 0, 0, 0, 0, 0, 0],  # 150 M over 3 years
        "opex": [0, 0, 10, 40, 60, 70, 80, 90, 100, 100],
        "systems": [0, 0, 0, 2, 4, 6, 8, 10, 10, 10],
        "price": 40.0,
        "hosted": [0, 0, 0, 5, 10, 20, 30, 40, 50, 60],
        "sensors": [0, 0, 2, 5, 10, 15, 20, 25, 30, 35],
        "gov_contracts": [10, 30, 50, 50, 40, 30, 30, 30, 30, 30],
        "exit_multiple": 8,
    },
}
GM = {"systems": 0.5, "hosted": 0.7, "sensors": 0.4, "gov_contracts": 0.2}


def run(name: str, s: dict) -> dict:
    rows, cum, npv = [], 0.0, 0.0
    payback_year = None
    for y in YEARS:
        rev_sys = s["systems"][y] * s["price"]
        rev = {"systems": rev_sys, "hosted": s["hosted"][y], "sensors": s["sensors"][y],
               "gov_contracts": s["gov_contracts"][y]}
        gross = sum(rev[k] * GM[k] for k in rev)
        cash = gross - s["programme"][y] - s["opex"][y]
        cum += cash
        npv += cash / (1 + R) ** y
        if payback_year is None and cum >= 0 and y > 0:
            payback_year = 2027 + y
        rows.append({"year": 2027 + y, "revenue": sum(rev.values()), "revenue_mix": rev,
                     "gross_profit": gross, "programme": s["programme"][y], "opex": s["opex"][y],
                     "cash": cash, "cumulative": cum})
    rev_y7 = rows[7]["revenue"]
    exit_value = rev_y7 * s["exit_multiple"]
    # value at year 7 (2034) discounted; equity return on the programme + opex funded to date
    funded = -min(r["cumulative"] for r in rows)  # peak cash need
    out = {"rows": rows, "payback_year_operating": payback_year, "peak_cash_need_EURm": funded,
           "npv_10y_operating_EURm": npv, "revenue_2034_EURm": rev_y7,
           "exit_value_2034_EURm": exit_value,
           "exit_multiple_on_peak_funding": exit_value / funded if funded else None,
           "npv_incl_exit_EURm": npv + exit_value / (1 + R) ** 7}
    return out


results = {name: run(name, s) for name, s in SCENARIOS.items()}
OUT.write_text(json.dumps(results, indent=1))
for name, r in results.items():
    print(f"\n== {name}")
    print("  year   revenue  gross  programme  opex   cash   cumulative")
    for row in r["rows"]:
        print(f"  {row['year']}  {row['revenue']:7.1f} {row['gross_profit']:6.1f} "
              f"{row['programme']:9.1f} {row['opex']:5.1f} {row['cash']:6.1f} {row['cumulative']:10.1f}")
    print(f"  peak cash need EUR {r['peak_cash_need_EURm']:.0f} M; operating payback year: "
          f"{r['payback_year_operating']}; 10-y NPV (operating only) EUR {r['npv_10y_operating_EURm']:.0f} M")
    print(f"  2034 revenue EUR {r['revenue_2034_EURm']:.0f} M; exit value at {SCENARIOS[name]['exit_multiple']}x = "
          f"EUR {r['exit_value_2034_EURm']:.0f} M = {r['exit_multiple_on_peak_funding']:.1f}x peak funding; "
          f"NPV incl. exit EUR {r['npv_incl_exit_EURm']:.0f} M")
