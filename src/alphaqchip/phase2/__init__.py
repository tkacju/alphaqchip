"""AlphaQChip Phase II: physics-constrained architecture discovery.

Modules:
- ``en_memory``: coupled electron-nuclear Lindblad memory (no-go audit, item 1).
- ``readout``: readout-time analysis separating technology from physical bounds (item 2).
- ``leakage``: leakage-aware memory simulation without ideal leakage removal (item 5).
- ``readout_corr``: majority-vote readout with correlated shot failures (item 6).
- ``spectators``: exact few-molecule spectator and pulse-crosstalk dynamics (item 7, candidate C).
- ``metrics``: QEC metrics defined separately (Task 5).
- ``trajectories``: full-manifold 5-molecule trajectories vs Pauli-twirled Stim (Task 5).
- ``sic``: SiC PL6 electron-nuclear register benchmark (candidate A).

Scripts: ``scripts/phase2_*.py``. Documents: ``docs/phase2/``.
"""
