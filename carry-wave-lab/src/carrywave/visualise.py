"""
Visualisation utilities for carry-wave space-time diagrams.

The primary plot is a heatmap where:
  - x-axis = bit position (LSB on the left)
  - y-axis = timestep (t=0 at the top)
  - colour = event type (empty / generated / propagated / terminated)

This is analogous to a standard cellular automaton evolution plot.
"""

from __future__ import annotations

from pathlib import Path
from typing import List, Optional

import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import numpy as np

from .simulator import CarryTrace, CellState
from .metrics import TraceMetrics


# Colour map: empty=white, generated=red, propagated=blue, terminated=green.
_COLORS = ["#ffffff", "#e63946", "#457b9d", "#2a9d8f", "#264653"]
_CMAP = mcolors.ListedColormap(_COLORS)
_BOUNDS = [-0.5, 0.5, 1.5, 2.5, 3.5, 4.5]
_NORM = mcolors.BoundaryNorm(_BOUNDS, _CMAP.N)


def plot_trace(
    trace: CarryTrace,
    title: Optional[str] = None,
    save_path: Optional[str | Path] = None,
    show: bool = False,
) -> None:
    """Plot a carry-wave space-time diagram.

    Parameters
    ----------
    trace : CarryTrace
        Completed simulation trace.
    title : str, optional
        Plot title.  Defaults to "a + b".
    save_path : str or Path, optional
        If provided, save the figure to this path.
    show : bool
        Whether to call plt.show().
    """
    fig, ax = plt.subplots(figsize=(max(8, trace.bit_width * 0.3), max(4, trace.grid.shape[0] * 0.4)))

    ax.imshow(
        trace.grid,
        cmap=_CMAP,
        norm=_NORM,
        aspect="auto",
        interpolation="nearest",
        origin="upper",
    )

    if title is None:
        title = f"{trace.a} + {trace.b} = {trace.result}  (w={trace.bit_width})"
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("Bit position (LSB → MSB)")
    ax.set_ylabel("Timestep")

    # Legend.
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor=_COLORS[1], label="Generated"),
        Patch(facecolor=_COLORS[2], label="Propagated"),
        Patch(facecolor=_COLORS[3], label="Terminated"),
    ]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=8)

    plt.tight_layout()
    if save_path:
        Path(save_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=150, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)


def plot_metric_histogram(
    values: List[float] | np.ndarray,
    metric_name: str,
    title: Optional[str] = None,
    save_path: Optional[str | Path] = None,
    show: bool = False,
) -> None:
    """Plot a histogram of a metric across many samples.

    Parameters
    ----------
    values : array-like
        Metric values from an ensemble of additions.
    metric_name : str
        Name of the metric (used as x-axis label).
    title : str, optional
        Plot title.
    save_path : str or Path, optional
        If provided, save the figure.
    show : bool
        Whether to call plt.show().
    """
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(values, bins="auto", color="#457b9d", edgecolor="#1d3557", alpha=0.8)
    ax.set_xlabel(metric_name)
    ax.set_ylabel("Count")
    if title:
        ax.set_title(title, fontsize=10)
    else:
        ax.set_title(f"Distribution of {metric_name}", fontsize=10)

    plt.tight_layout()
    if save_path:
        Path(save_path).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(save_path, dpi=150, bbox_inches="tight")
    if show:
        plt.show()
    plt.close(fig)
