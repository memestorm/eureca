#!/usr/bin/env python3
"""
Experiment 002: Offset sweep — n + (n >> k) for k = 1..16.

Measures how shift offset affects carry chain length.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
import matplotlib.pyplot as plt
from carrywave import simulate_addition, compute_metrics

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BIT_WIDTH = 32
COUNT = 5000
SEED = 42
MAX_K = 16


def run():
    rng = np.random.default_rng(SEED)
    upper = (1 << BIT_WIDTH) - 1

    # Pre-generate operands (shared across all k values for fair comparison).
    operands = rng.integers(0, upper, size=COUNT, endpoint=True)

    mean_props = []
    max_props = []
    std_props = []
    mean_densities = []

    print(f"Offset sweep: n + (n >> k), k=1..{MAX_K}")
    print(f"  bit_width={BIT_WIDTH}, count={COUNT}, seed={SEED}")
    print()

    for k in range(1, MAX_K + 1):
        props = []
        densities = []
        for n in operands:
            n = int(n)
            b = n >> k
            trace = simulate_addition(n, b, bit_width=BIT_WIDTH)
            m = compute_metrics(trace)
            props.append(m.max_propagation_distance)
            densities.append(m.event_density)

        props = np.array(props)
        densities = np.array(densities)
        mean_props.append(props.mean())
        max_props.append(props.max())
        std_props.append(props.std())
        mean_densities.append(densities.mean())
        print(f"  k={k:>2}: mean_prop={props.mean():.2f}  max={props.max():<3}  "
              f"std={props.std():.2f}  density={densities.mean():.4f}")

    # Also compute random baseline for comparison.
    print("\n  Computing random baseline...")
    rand_b = rng.integers(0, upper, size=COUNT, endpoint=True)
    rand_props = []
    for a, b in zip(operands, rand_b):
        trace = simulate_addition(int(a), int(b), bit_width=BIT_WIDTH)
        m = compute_metrics(trace)
        rand_props.append(m.max_propagation_distance)
    rand_mean = np.mean(rand_props)
    print(f"  random baseline: mean_prop={rand_mean:.2f}")

    # Plot: mean propagation vs k.
    ks = list(range(1, MAX_K + 1))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    ax1.plot(ks, mean_props, "o-", color="#e63946", linewidth=2, markersize=6, label="n + (n >> k)")
    ax1.axhline(rand_mean, color="#457b9d", linestyle="--", linewidth=1.5, label="random baseline")
    ax1.fill_between(ks,
                     np.array(mean_props) - np.array(std_props),
                     np.array(mean_props) + np.array(std_props),
                     alpha=0.15, color="#e63946")
    ax1.set_xlabel("Shift offset k")
    ax1.set_ylabel("Mean max propagation distance")
    ax1.set_title("Carry chain length vs shift offset")
    ax1.legend()
    ax1.set_xticks(ks)
    ax1.grid(True, alpha=0.3)

    ax2.plot(ks, mean_densities, "s-", color="#2a9d8f", linewidth=2, markersize=6)
    ax2.set_xlabel("Shift offset k")
    ax2.set_ylabel("Mean event density")
    ax2.set_title("Space-time occupancy vs shift offset")
    ax2.set_xticks(ks)
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp002_offset_sweep.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp002_offset_sweep.png'}")


if __name__ == "__main__":
    run()
