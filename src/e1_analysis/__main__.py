"""Command line: ``python -m e1_analysis {simulate,analyze,power,verify-criteria}``."""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

from e1_analysis import criteria as crit
from e1_analysis.analyze import analyze_path, markdown
from e1_analysis.power import READOUTS, Prediction, shots_for
from e1_analysis.schema import write
from e1_analysis.simulate import default_design_for, scenario, simulate


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="e1_analysis", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("simulate", help="write a synthetic dataset")
    s.add_argument("--out", required=True)
    s.add_argument("--scenario", default="protected",
                   choices=("protected", "unprotected", "background", "spurious", "intrinsic"))
    s.add_argument("--protocol", default="flip", choices=("flip", "no_flip"))
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--drift", type=float, default=0.0)
    a = sub.add_parser("analyze", help="run the pre-registered analysis on a dataset")
    a.add_argument("dataset")
    a.add_argument("--criteria", default=str(crit.DEFAULT))
    a.add_argument("--json", help="write the full report here")
    a.add_argument("--markdown", help="write a readable report here")
    p = sub.add_parser("power", help="precision, pass probability and time of the design")
    p.add_argument("--protocol", default="flip", choices=("flip", "no_flip"))
    p.add_argument("--target", type=float, default=0.9)
    v = sub.add_parser("verify-criteria", help="print the criteria hash and check the sidecar")
    v.add_argument("file", nargs="?", default=str(crit.DEFAULT))
    args = ap.parse_args(argv)

    if args.cmd == "simulate":
        cri, h = crit.load()
        gamma = cri["predictions"][args.protocol]["gamma_sq_per_rep"]
        ds = simulate(default_design_for(args.protocol, gamma), scenario(args.scenario),
                      seed=args.seed, criteria_sha256=h, drift=args.drift,
                      dataset_id=f"synthetic-{args.scenario}-{args.protocol}-{args.seed}")
        write(ds, args.out)
        print(f"wrote {args.out}: {len(ds.records)} records (SYNTHETIC)")
        return 0
    if args.cmd == "analyze":
        rep = analyze_path(args.dataset, args.criteria)
        if args.json:
            Path(args.json).write_text(json.dumps(rep, indent=1, default=float))
        md = markdown(rep)
        if args.markdown:
            Path(args.markdown).write_text(md)
        print(md)
        return 0 if not rep["validation"]["errors"] else 2
    if args.cmd == "power":
        cri, _ = crit.load()
        pr = cri["predictions"][args.protocol]
        pred = Prediction(gamma_zq_on=pr["zq_backaction_per_rep"], gamma_zq_off=0.0,
                          gamma_sq_on=pr["gamma_sq_per_rep"], gamma_sq_off=0.0,
                          dzz=pr["dZZ_mapped_at_0.9"])
        base = default_design_for(args.protocol, pr["gamma_sq_per_rep"])
        out = {}
        for name, ro in READOUTS.items():
            row = {}
            for test in ("T1", "T2", "T3"):
                d, ev = shots_for(base, pred, ro, test, args.target)
                row[test] = {"shots_per_row": d.shots_per_row, "hours": ev["hours"][test],
                             "p_pass": ev["p_pass"][test]}
            out[name] = row
        print(json.dumps({"protocol": args.protocol, "prediction": asdict(pred),
                          "target": args.target, "designs": out}, indent=1, default=float))
        return 0
    res = crit.verify(args.file)
    print(json.dumps(res, indent=1))
    return 0 if res["matches_sidecar"] else 1


if __name__ == "__main__":
    sys.exit(main())
