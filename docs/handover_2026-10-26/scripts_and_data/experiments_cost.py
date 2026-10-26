"""Cost of running the seven deciding experiments in parallel (2026-10-25). EUR thousands, [A] throughout.
Lean = partner labs own the setups, minimal redundancy, 12 months; base = one own 77 K optical setup +
3 partner labs, 15 months; high = two own setups, redundancy on experiments 4-6, 5 labs, 18 months.
Anchors: standard Element Six quantum-grade plates USD 565-1,900 (e6cvd/Thorlabs listings, 2026);
isotopically enriched plates are quote-based (assumed EUR 10-30k); loaded staff cost EUR 90k/FTE-year
blended CZ/EU; contingency 20/25/30 %."""
import json, sys
direct = {  # (lean, base, high)
 "E1 nuclear-memory readout at 77 K (flood)":            (130, 260, 450),
 "E2 electrode readout at 77 K (Nesladek contract + cryostat + electronics + fab)": (510, 800, 1270),
 "E3 two NVs <= 20 nm resolved by electrodes (pairs, fab, metrology)": (290, 560, 950),
 "E4 two-NV gate <= 1e-3 (pairs, control electronics, time)": (290, 570, 900),
 "E5 3x3-5x5 always-on lattice (implantation campaigns, fab, measurement)": (400, 800, 1300),
 "E6 T2 of NVs 20-40 nm under electrodes (growth runs, surfaces, measurement)": (270, 550, 850),
 "E7 ordered 20 nm array yield (process dev, fab, yield metrology)": (330, 650, 1100),
}
shared = {
 "77 K optical setups (cryostat, confocal, SPADs, 1 T Halbach): 0 / 1 / 2": (0, 600, 1400),
 "microwave chain (<= 0.5 T X/Ku band first; Ka band for 1 T)": (80, 150, 300),
 "cleanroom and e-beam access contracts (CEITEC etc.)": (100, 200, 350),
 "control electronics, FPGA, software infrastructure (shared with Quantivex-D)": (100, 250, 400),
 "lab fit-out and space": (0, 200, 500),
 "12C-enriched diamond pool (15-30 plates, quote-based)": (150, 400, 800),
}
team = {"FTE": (8, 14, 20), "months": (12, 15, 18), "loaded_k_per_fte_year": 90}
other = {"project management, legal, IP agreement, export counsel": (100, 250, 400)}
contingency = (0.20, 0.25, 0.30)
rows = []
tot = [0, 0, 0]
def add(label, v):
    rows.append((label, v)); 
    for i in range(3): tot[i] += v[i]
for k, v in direct.items(): add(k, v)
for k, v in shared.items(): add(k, v)
tv = tuple(round(team["FTE"][i] * team["months"][i] / 12 * team["loaded_k_per_fte_year"]) for i in range(3))
add(f"team: {team['FTE']} FTE for {team['months']} months", tv)
for k, v in other.items(): add(k, v)
sub = tuple(tot)
cont = tuple(round(sub[i] * contingency[i]) for i in range(3))
total = tuple(sub[i] + cont[i] for i in range(3))
print(f"{'item':80s} {'lean':>7s} {'base':>7s} {'high':>7s}")
for label, v in rows: print(f"{label[:80]:80s} {v[0]:7d} {v[1]:7d} {v[2]:7d}")
print(f"{'subtotal':80s} {sub[0]:7d} {sub[1]:7d} {sub[2]:7d}")
print(f"{'contingency 20/25/30 %':80s} {cont[0]:7d} {cont[1]:7d} {cont[2]:7d}")
print(f"{'TOTAL (EUR k)':80s} {total[0]:7d} {total[1]:7d} {total[2]:7d}")
d7 = tuple(sum(v[i] for v in direct.values()) for i in range(3))
print(f"direct experiment costs only: {d7}; wall-clock {team['months']} months in parallel")
json.dump({"rows": rows, "subtotal": sub, "contingency": cont, "total_EURk": total, "direct_only": d7,
           "months": team["months"]}, open(sys.argv[1], "w"), indent=1)
