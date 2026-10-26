"""AlphaQChip Phase III: closed-loop control, protected nuclear qubits and physical leakage
repair.

Modules:
- ``nv_optics``: an explicit NV optical cycle with charge states and the exact averaged channel
  on any set of nuclear spins (Part A3); a Gillespie trajectory cross-check.
- ``lattice_pairs``: diamond lattice sites, C3v orbits, protected-pair search and screening
  yield (Part A5).
- ``pair_control``: exact electron-nuclear DD gates with hardware errors, selective RF
  rotations, T1 event costs (Part A1 / A2).
- ``pair_qec``: the phase-flip code on protected pairs, with explicit channels; the [[5,1,3]]
  lower bound (Part A4).
- ``nc60_lru``: a physically specified leakage detection and repair operation for S = 3/2
  N@C60 registers (Part B2).

Scripts: ``scripts/phase3_*.py``. Documents: ``docs/phase3/``.
"""
