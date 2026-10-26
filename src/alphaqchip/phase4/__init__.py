"""Phase IV: independent physics validation and experimental readiness.

Modules:
- ``flag_channel``: the complete target-flag-environment channel of the Phase III leakage
  repair, for every initial flag state, with physical resets (Task 1).
- ``island_sampler``: the island memory with periodic explicit repair, per-molecule flag
  tracking and an optional erasure-aware decoder (Task 1).
- ``frames``: an independent Pauli-frame surface-code simulator and decoder graph (Task 5).
- ``coherent_rep``: exact state-vector repetition codes with shared quasi-static detuning
  (Task 5).
- ``nv_control``: control Lie algebra, interaction-cost bounds and two optimal-control solvers
  for the NV electron, 14N and a 13C pair (Task 2).
- ``e1_sequence``: the executable E1 sequence with SPAM, sampling and drift (Task 3).
- ``m4a_model``: nitrogen-memory signatures under competing noise models and value of
  information with explicit priors (Task 4).

Phase I-III code and results are not modified.
"""
