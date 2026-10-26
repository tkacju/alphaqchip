"""Phase II Task 5: Stim (Pauli-twirled channels) against full-manifold trajectories.

**Model** (alphaqchip.phase2.trajectories): a 5-molecule phase-flip memory (3 data, 2
ancillas), simulated with exact state-vector trajectories:
- 4 levels per molecule (1024 states), so leakage to |+-3/2> is kept;
- the CZ from the real dipolar evolution;
- Gaussian pulses with D';
- quasi-static detuning per molecule and shot.

The same circuit is then sampled in Stim with the Pauli-twirled channels of the same gates
(leakage folded in as depolarising).

**Cases:** 3.5 and 4.3 nm pitch; quasi-static rms 0 / 60 / 150 kHz; 1 and 3 rounds.
- 3000 trajectories per point (seed 10 + R);
- 400,000 Stim shots (seed R);
- 150 detuning samples for the twirl.

Output: docs/phase2/data/trajectory_crosscheck.json.
"""

from __future__ import annotations

import json
from pathlib import Path

from alphaqchip.phase2.trajectories import TrajParams, run_memory, stim_memory, twirled_channels

OUT = Path("docs/phase2/data")
TRAJ_SHOTS = 3000
STIM_SHOTS = 400_000
CASES = (
    ("3.5 nm, sigma 0 (coherent gate errors only)",
     TrajParams(j_hz=52.04e6 / 3.5**3, sigma_hz=0.0)),
    ("4.3 nm, sigma 0", TrajParams(sigma_hz=0.0)),
    ("4.3 nm, sigma 150 kHz, no idle", TrajParams(sigma_hz=150e3, idle_s=0.0)),
    ("4.3 nm, sigma 150 kHz", TrajParams(sigma_hz=150e3)),
    ("3.5 nm, sigma 60 kHz", TrajParams(j_hz=52.04e6 / 3.5**3, sigma_hz=60e3)),
)


def main() -> None:
    rows = []
    for label, p in CASES:
        ch = twirled_channels(p, samples=150)
        for rounds in (1, 3):
            tr = run_memory(p, rounds, TRAJ_SHOTS, seed=10 + rounds)
            st = stim_memory(ch, rounds, STIM_SHOTS, seed=rounds)
            k = tr["logical_error"] * TRAJ_SHOTS
            sd = (max(k, 1) ** 0.5) / TRAJ_SHOTS
            rows.append({"case": label, "rounds": rounds, "trajectories": tr["logical_error"],
                         "trajectories_sd": sd, "twirled_stim": st, "leak_2q": ch["leak_2q"],
                         "leak_1q": ch["leak_1q"]})
            ratio = f"{tr['logical_error'] / st:.2f}" if st > 0 else "n/a"
            print(f"{label:48s} R={rounds} traj {tr['logical_error']:.4f} +- {sd:.4f} "
                  f"stim {st:.4f} ratio {ratio}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "trajectory_crosscheck.json").write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
