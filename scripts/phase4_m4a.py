"""Phase IV, Task 4: the M4a nitrogen-memory experiment package (model side).

**Outputs:**
- **Signature table** of the competing T2n(T, m_S) models, calibrated to Brown et al. 2011
  for pristine 15N@C60. Discriminators: temperature, m_S ratio, nuclear CPMG,
  concentration.
- **Value of information** for M4a with explicit subjective priors and its sensitivity: the
  prior median of the derivative's T2n, its width, the cost of M4a and the cost of the gated
  programme step. The Phase III ranking used P(stop) ~ 0.4 [A]; this recomputes it from
  stated priors.

Output: docs/phase4/data/m4a.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from alphaqchip.phase4 import m4a_model as m4

OUT = Path("docs/phase4/data")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    base = m4.voi(m4.VoIInputs())
    pristine = m4.voi(m4.VoIInputs(mu_log10=math.log10(0.135), sd_log10=0.15))
    phase3_like = m4.voi(m4.VoIInputs(mu_log10=math.log10(0.03), sd_log10=0.8))
    sens = m4.voi_sensitivity()
    per_euro = sorted(r["per_euro"] for r in sens)
    out = {
        "anchor": m4.info(),
        "signatures": m4.signature_table(),
        "voi_baseline_derivative_prior": {"inputs": m4.VoIInputs().__dict__, **base},
        "voi_if_target_were_pristine_15N@C60": pristine,
        "voi_phase3_like_prior (P_stop ~ 0.4)": phase3_like,
        "voi_sensitivity_range_per_euro": [per_euro[0], per_euro[len(per_euro) // 2],
                                           per_euro[-1]],
        "voi_sensitivity": sens,
    }
    (OUT / "m4a.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: v for k, v in out.items() if k not in ("voi_sensitivity",
                                                                 "signatures")},
                     indent=1, default=float)[:2000])
    for row in out["signatures"]:
        print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in row.items()})


if __name__ == "__main__":
    main()
