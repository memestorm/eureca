"""
Canonical carry-active span metric.

Single metric: max_forward_span

Definition:
    For a G/P/K field of width w, for every position j such that s_j = G,
    compute the number of consecutive positions from j onward (including j)
    until the position before the next K. If no K occurs before the boundary,
    the span ends at w-1.

    More precisely: starting at G position j, the forward span is the length
    of the maximal interval [j, j+L-1] such that for all i in [j+1, j+L-1]
    we have s_i != K (s_j = G is given). Equivalently, L is the distance from
    j to the first K at or after j+1, or to the word boundary if no such K
    exists.

    The metric is the maximum of these spans over all G positions.
    If there are no G positions, the metric is 0.

NOTE: This does NOT include the terminal K site. The span measures the
number of positions where the carry is alive (generated or propagated),
starting from and including the G site itself.

Equivalence to the recurrence:
    Starting from G at position j, the carry is alive at positions j, j+1, ...
    as long as c_i = g_i | (p_i & c_{i-1}) remains true. The carry is alive
    AT the G site (it generates), and at subsequent P or G sites (propagated
    or regenerated). It dies when it hits K. The span counts positions where
    carry is alive, NOT the position where it dies.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .simulator import CarryTrace, CellState


@dataclass
class TraceMetrics:
    """Summary metrics for a single carry-wave trace.

    Attributes
    ----------
    max_forward_span : int
        The canonical metric. Maximum forward span from any G site:
        number of consecutive non-K positions starting from (and including)
        a G site, until the next K or word boundary.
    ripple_max_chain : int
        Alias for max_forward_span (backward compatibility).
    global_active_component_max : int
        Alias for max_forward_span (backward compatibility).
    max_propagation_distance : int
        Alias for max_forward_span (backward compatibility).
    total_carry_events : int
        Total number of non-empty cells in the space-time grid.
    carry_lifetime : int
        Number of timesteps that contain at least one carry event.
    num_chains : int
        Number of independent carry chains (GENERATED events at t=0).
    occupied_volume : int
        Same as total_carry_events.
    event_density : float
        Fraction of the space-time grid that is occupied.
    """

    max_forward_span: int
    ripple_max_chain: int
    global_active_component_max: int
    max_propagation_distance: int
    total_carry_events: int
    carry_lifetime: int
    num_chains: int
    occupied_volume: int
    event_density: float


def max_forward_span_from_field(field: np.ndarray) -> int:
    """Compute max_forward_span directly from a G/P/K field array.

    field: 1D array where 0=K, 1=G, 2=P.

    For every G site at position j, count consecutive non-K positions
    starting from j (including j itself) until the next K or end of array.
    Return the maximum such count.
    """
    w = len(field)
    max_span = 0
    for j in range(w):
        if field[j] == 1:  # G site
            span = 1  # Count the G site itself.
            for i in range(j + 1, w):
                if field[i] == 0:  # K site — stop before it.
                    break
                span += 1
            max_span = max(max_span, span)
    return max_span


def _compute_max_forward_span(a: int, b: int, bit_width: int) -> int:
    """Compute max_forward_span from operand integers.

    For each G site at position j (where a_j=1, b_j=1), count how many
    consecutive non-K positions follow (including j). A non-K position
    is one where a_i | b_i != 0 (i.e., not both zero).
    """
    max_span = 0
    for j in range(bit_width):
        aj = (a >> j) & 1
        bj = (b >> j) & 1
        if aj == 1 and bj == 1:  # G site
            span = 1  # Count position j.
            for i in range(j + 1, bit_width):
                ai = (a >> i) & 1
                bi = (b >> i) & 1
                if ai == 0 and bi == 0:  # K site — stop.
                    break
                span += 1
            max_span = max(max_span, span)
    return max_span


def compute_metrics(trace: CarryTrace) -> TraceMetrics:
    """Compute all metrics for a given trace.

    Parameters
    ----------
    trace : CarryTrace
        A completed carry-wave simulation.

    Returns
    -------
    TraceMetrics
    """
    grid = trace.grid
    timesteps, bit_width = grid.shape

    # Total carry events: any non-empty cell.
    occupied = grid > 0
    total_carry_events = int(np.sum(occupied))

    # Carry lifetime: number of rows with at least one event.
    carry_lifetime = int(np.sum(np.any(occupied, axis=1)))

    # Event density.
    total_cells = timesteps * bit_width
    event_density = total_carry_events / total_cells if total_cells > 0 else 0.0

    # Count chains (GENERATED events at t=0).
    num_chains = 0
    for i in range(bit_width):
        if grid[0, i] == CellState.GENERATED:
            num_chains += 1

    # Canonical metric: max_forward_span from operand integers.
    mfs = _compute_max_forward_span(trace.a, trace.b, bit_width)

    return TraceMetrics(
        max_forward_span=mfs,
        ripple_max_chain=mfs,
        global_active_component_max=mfs,
        max_propagation_distance=mfs,
        total_carry_events=total_carry_events,
        carry_lifetime=carry_lifetime,
        num_chains=num_chains,
        occupied_volume=total_carry_events,
        event_density=event_density,
    )
