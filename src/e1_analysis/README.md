# e1_analysis

The pre-registered analysis for experiment E1: a protected 13C-pair memory under repeated NV
readout at room temperature. It is standalone: Python >= 3.11, numpy and scipy, and no
other project code.

## Use

```
python -m e1_analysis verify-criteria                  # hash of the frozen criteria
python -m e1_analysis simulate --out demo --scenario protected
python -m e1_analysis analyze demo --json report.json --markdown report.md
python -m e1_analysis power --protocol flip            # shots and hours per test
```

With the package unpacked in a directory `DIR`, prefix the commands with
`PYTHONPATH=DIR`.

## Files

| file | content |
|---|---|
| `schema.py` | the raw-data format `e1-raw-1` (`manifest.json` + `records.csv`) and its validation |
| `analyze.py` | normalisation, phase cycling, receiver alternation, fits, gates G1-G8, tests T1-T3 |
| `fit.py` | weighted complex-exponential fits; profile-likelihood bounds |
| `model.py`, `simulate.py` | the measurement model and synthetic datasets (always labelled synthetic) |
| `power.py` | precision, pass probability and time per design and readout |
| `criteria/e1_criteria_v1.json` (+ `.sha256`) | the frozen pre-registered criteria |

## Rules

- **The criteria are frozen.** A changed file has a different hash, and the report then says
  it is not the pre-registered analysis.
- **The manifest records the criteria hash and the frozen grids before data are taken.**
- **Gates only block.** A failed validity gate makes a test INCONCLUSIVE. It never makes a
  pass.
