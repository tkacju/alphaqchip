"""Layout figures (needs matplotlib; skipped without it)."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from alphaqchip.layout.netlist import DATA, LayoutNetlist


def plot_layouts(
    netlist: LayoutNetlist,
    layouts: dict[str, tuple[np.ndarray, dict[str, float]]],
    path: Path,
    title: str,
) -> Path | None:
    """One panel per method: cells (circles data, squares measure), intended couplings
    coloured by log10(|J| / J_design), the in-plane field direction. Positions in pitch
    units."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection
    except ImportError:
        return None
    from alphaqchip.layout.proxy import LayoutProxy

    proxy = LayoutProxy(netlist, "cpu")
    pitch = netlist.physics.reference_pitch_m
    j_ref = netlist.physics.reference_coupling_hz
    n = len(layouts)
    cols = min(n, 4)
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.2 * rows), squeeze=False)
    data = netlist.kinds == DATA
    field = np.asarray(netlist.physics.field_direction)
    mappable: Any = None
    for ax, (method, (pos, metrics)) in zip(axes.flat, layouts.items(), strict=False):
        out = proxy.evaluate_np(pos * pitch, details=True)
        strength = np.log10(np.abs(out["J_edge"][0]) / j_ref)
        segments = [[pos[a], pos[b]] for a, b in netlist.edges]
        lines = LineCollection(segments, cmap="viridis", linewidths=2.0)
        lines.set_array(strength)
        lines.set_clim(-1.0, 1.0)
        ax.add_collection(lines)
        mappable = lines
        ax.scatter(*pos[data].T, s=40, c="black", marker="o", zorder=3, label="data")
        ax.scatter(*pos[~data].T, s=40, c="tab:red", marker="s", zorder=3, label="measure")
        if np.linalg.norm(field[:2]) > 0.1:  # in-plane field component, axes coordinates
            b = field[:2] / np.linalg.norm(field[:2])
            tail = np.array([0.12, 0.12])
            ax.annotate(
                "",
                xy=tuple(tail + 0.14 * b),
                xytext=tuple(tail),
                xycoords="axes fraction",
                arrowprops={"arrowstyle": "->", "lw": 2, "color": "tab:blue"},
            )
            ax.text(*(tail + 0.18 * b), "B", transform=ax.transAxes, fontsize=9, color="tab:blue")
        else:
            ax.text(0.04, 0.04, "B out of plane", transform=ax.transAxes, fontsize=8)
        ax.set_aspect("equal")
        ax.autoscale_view()
        ax.margins(0.08)
        ax.set_title(
            f"{method}\ncost {metrics['cost']:.3f}  p_eff {metrics['p_eff']:.3g}", fontsize=9
        )
        ax.set_xlabel("x / pitch")
        ax.set_ylabel("y / pitch")
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    if mappable is not None:
        fig.colorbar(mappable, ax=axes, shrink=0.6, label="log10 |J| / J(design)")
    fig.suptitle(title, fontsize=11)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path
