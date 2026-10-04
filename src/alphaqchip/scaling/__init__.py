"""Scalability: how an architecture behaves from one cell to many logical qubits.

* :mod:`~alphaqchip.scaling.structure` - structural relations (line counts,
  crowding, perimeter escape, crosstalk lattice sums, surface-code routing)
* :mod:`~alphaqchip.scaling.rollup` - hierarchy roll-up for N cells and for
  L logical qubits, and the credible-path checks
* :mod:`~alphaqchip.scaling.laws` - empirical scaling-law classification

The pipeline stage is :class:`alphaqchip.evaluation.scaling_stage.ToyScalingStage`.
See docs/scalability.md.
"""
