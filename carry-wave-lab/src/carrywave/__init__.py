"""carry-wave-lab: binary addition as a space-time carry-propagation process."""

from .simulator import simulate_addition, CarryEvent, CarryTrace
from .metrics import compute_metrics, TraceMetrics, max_forward_span_from_field
from .generators import (
    random_pairs,
    n_plus_one,
    n_plus_n,
    n_plus_shifted,
    n_plus_reversed,
    near_powers_of_two,
)
from .visualise import plot_trace, plot_metric_histogram

__all__ = [
    "simulate_addition",
    "CarryEvent",
    "CarryTrace",
    "compute_metrics",
    "TraceMetrics",
    "random_pairs",
    "n_plus_one",
    "n_plus_n",
    "n_plus_shifted",
    "n_plus_reversed",
    "near_powers_of_two",
    "plot_trace",
    "plot_metric_histogram",
]
