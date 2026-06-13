#!/usr/bin/env python3
"""
Demo script: run several carry-wave experiments, print metrics, save plots.

Usage:
    python scripts/run_demo.py
"""

import sys
from pathlib import Path

# Allow running from the carry-wave-lab directory.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from carrywave import (
    simulate_addition,
    compute_metrics,
    random_pairs,
    n_plus_one,
    n_plus_n,
    n_plus_shifted,
    n_plus_reversed,
    near_powers_of_two,
    plot_trace,
    plot_metric_histogram,
)

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
BIT_WIDTH = 16
ENSEMBLE_SIZE = 500


def run_assertions():
    """Verify correctness on small known additions."""
    cases = [
        (3, 1, 4),
        (7, 1, 8),
        (15, 1, 16),
        (5, 3, 8),
        (255, 1, 256),
        (0, 0, 0),
        (1, 1, 2),
    ]
    print("=== Correctness checks ===")
    for a, b, expected in cases:
        trace = simulate_addition(a, b, bit_width=16)
        assert trace.result == expected, f"FAIL: {a} + {b} = {trace.result}, expected {expected}"
        print(f"  {a:>5} + {b:<5} = {trace.result:<5}  ✓")
    print()


def run_single_trace_demos():
    """Generate and save individual space-time diagrams."""
    print("=== Single trace demos ===")
    demos = [
        ("n_plus_1__all_ones", 15, 1),
        ("n_plus_1__long_chain", 0b0111111111111111, 1),
        ("n_plus_n__dense", 0b1010101010101010, 0b1010101010101010),
        ("structured__near_power", (1 << 12) - 1, 5),
    ]
    for name, a, b in demos:
        trace = simulate_addition(a, b, bit_width=BIT_WIDTH)
        metrics = compute_metrics(trace)
        print(f"  {name}: {a} + {b} = {trace.result}")
        print(f"    max_prop={metrics.max_propagation_distance}  chains={metrics.num_chains}  "
              f"events={metrics.total_carry_events}  density={metrics.event_density:.3f}")
        plot_trace(trace, title=name, save_path=OUTPUT_DIR / f"trace_{name}.png")
    print()


def run_ensemble(name, generator, bit_width=BIT_WIDTH, count=ENSEMBLE_SIZE):
    """Run an ensemble and report aggregate statistics."""
    print(f"  [{name}] running {count} additions at {bit_width} bits...")
    max_props = []
    densities = []
    chain_counts = []

    for a, b in generator(bit_width=bit_width, count=count, seed=42):
        trace = simulate_addition(a, b, bit_width=bit_width)
        m = compute_metrics(trace)
        max_props.append(m.max_propagation_distance)
        densities.append(m.event_density)
        chain_counts.append(m.num_chains)

    import numpy as np
    max_props = np.array(max_props)
    densities = np.array(densities)

    print(f"    max_propagation: mean={max_props.mean():.2f}  max={max_props.max()}  "
          f"std={max_props.std():.2f}")
    print(f"    event_density:   mean={densities.mean():.4f}  max={densities.max():.4f}")

    # Save histograms.
    plot_metric_histogram(
        max_props,
        "Max propagation distance",
        title=f"{name}: max carry propagation",
        save_path=OUTPUT_DIR / f"hist_{name}_max_prop.png",
    )
    plot_metric_histogram(
        densities,
        "Event density",
        title=f"{name}: event density",
        save_path=OUTPUT_DIR / f"hist_{name}_density.png",
    )


def run_ensemble_experiments():
    """Run all structured ensembles."""
    print("=== Ensemble experiments ===")
    ensembles = [
        ("random_pairs", random_pairs),
        ("n_plus_one", n_plus_one),
        ("n_plus_n", n_plus_n),
        ("n_plus_shifted", n_plus_shifted),
        ("n_plus_reversed", n_plus_reversed),
        ("near_powers_of_two", near_powers_of_two),
    ]
    for name, gen in ensembles:
        run_ensemble(name, gen)
    print()


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Output directory: {OUTPUT_DIR}\n")

    run_assertions()
    run_single_trace_demos()
    run_ensemble_experiments()

    print(f"Done. Plots saved to {OUTPUT_DIR}/")
    print("\nSuggested first inspection:")
    print("  1. trace_n_plus_1__long_chain.png  — a maximal carry chain")
    print("  2. trace_structured__near_power.png — carries cascading from all-ones")
    print("  3. hist_near_powers_of_two_max_prop.png — distribution of chain lengths")
    print("  4. Compare hist_random_pairs_max_prop.png vs hist_n_plus_one_max_prop.png")


if __name__ == "__main__":
    main()
