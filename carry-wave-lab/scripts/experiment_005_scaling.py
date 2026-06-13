#!/usr/bin/env python3
"""
Experiment 005: Scaling validation — does the n+(n>>1) vs random gap
persist across bit widths and sample sizes?

This is the critical experiment: if the gap scales predictably,
it's paper-worthy.
"""

import sys
import random as pyrandom
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
import matplotlib.pyplot as plt
from carrywave import simulate_addition, compute_metrics

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
BIT_WIDTHS = [16, 32, 64, 128]
# Use larger samples for narrow widths (cheap), smaller for wide.
SAMPLE_SIZE_SMALL = 10_000
SAMPLE_SIZE_LARGE = 50_000


def run_ensemble(operands, transform_fn, bit_width):
    """Run an ensemble and return array of max propagation distances."""
    props = np.zeros(len(operands), dtype=np.int32)
    for i, n in enumerate(operands):
        n = int(n)
        b = transform_fn(n)
        trace = simulate_addition(n, b, bit_width=bit_width)
        m = compute_metrics(trace)
        props[i] = m.max_propagation_distance
    return props


def generate_operands(bit_width, sample_size, seed):
    """Generate random operand pairs, handling widths > 63 bits."""
    upper = (1 << bit_width) - 1
    if bit_width <= 63:
        rng = np.random.default_rng(seed)
        operands = [int(x) for x in rng.integers(0, upper, size=sample_size, endpoint=True)]
        rand_b = [int(x) for x in rng.integers(0, upper, size=sample_size, endpoint=True)]
    else:
        rng = pyrandom.Random(seed)
        operands = [rng.randint(0, upper) for _ in range(sample_size)]
        rand_b = [rng.randint(0, upper) for _ in range(sample_size)]
    return operands, rand_b


def run():
    print("=" * 60)
    print("Experiment 005: Scaling validation")
    print("  Does the n+(n>>1) advantage persist across bit widths?")
    print("=" * 60)
    print()

    results = {}

    for bit_width in BIT_WIDTHS:
        sample_size = SAMPLE_SIZE_LARGE if bit_width <= 32 else SAMPLE_SIZE_SMALL

        operands, rand_b = generate_operands(bit_width, sample_size, SEED)

        print(f"  bit_width={bit_width:>3}, n={sample_size:>7}:")

        # Random baseline.
        rand_props = np.zeros(sample_size, dtype=np.int32)
        for i in range(sample_size):
            trace = simulate_addition(operands[i], rand_b[i], bit_width=bit_width)
            rand_props[i] = compute_metrics(trace).max_propagation_distance

        # n + (n >> 1)
        shift_props = run_ensemble(operands, lambda n: n >> 1, bit_width)

        # n + (n >> 2) for comparison
        shift2_props = run_ensemble(operands, lambda n: n >> 2, bit_width)

        rand_mean = rand_props.mean()
        shift_mean = shift_props.mean()
        shift2_mean = shift2_props.mean()
        gap_1 = shift_mean - rand_mean
        gap_2 = shift2_mean - rand_mean
        ratio_1 = shift_mean / rand_mean if rand_mean > 0 else 0

        print(f"    random:    mean={rand_mean:.3f}  std={rand_props.std():.3f}")
        print(f"    n+(n>>1):  mean={shift_mean:.3f}  std={shift_props.std():.3f}  "
              f"gap={gap_1:+.3f}  ratio={ratio_1:.4f}")
        print(f"    n+(n>>2):  mean={shift2_mean:.3f}  std={shift2_props.std():.3f}  "
              f"gap={gap_2:+.3f}")
        print()

        results[bit_width] = {
            "sample_size": sample_size,
            "random_mean": rand_mean,
            "random_std": float(rand_props.std()),
            "shift1_mean": shift_mean,
            "shift1_std": float(shift_props.std()),
            "shift2_mean": shift2_mean,
            "shift2_std": float(shift2_props.std()),
            "gap_1": gap_1,
            "gap_2": gap_2,
            "ratio_1": ratio_1,
        }

    # --- Summary table ---
    print("\n" + "=" * 60)
    print("SUMMARY: Gap persistence across scales")
    print("=" * 60)
    print(f"{'Width':>6} {'N':>8} {'Random':>8} {'n>>1':>8} {'Gap':>7} {'Ratio':>7}")
    print("-" * 50)
    for bw in BIT_WIDTHS:
        s = results[bw]
        print(f"{bw:>6} {s['sample_size']:>8} {s['random_mean']:>8.3f} {s['shift1_mean']:>8.3f} "
              f"{s['gap_1']:>+7.3f} {s['ratio_1']:>7.4f}")

    # --- Plot: gap vs bit width ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    bws = BIT_WIDTHS
    gaps = [results[bw]["gap_1"] for bw in bws]
    ratios = [results[bw]["ratio_1"] for bw in bws]

    ax1.plot(bws, gaps, "o-", linewidth=2, markersize=8, color="#e63946")
    ax1.set_xlabel("Bit width")
    ax1.set_ylabel("Gap: mean(n>>1) - mean(random)")
    ax1.set_title("Absolute gap in max propagation distance")
    ax1.grid(True, alpha=0.3)
    ax1.set_xscale("log", base=2)

    ax2.plot(bws, ratios, "s-", linewidth=2, markersize=8, color="#2a9d8f")
    ax2.set_xlabel("Bit width")
    ax2.set_ylabel("Ratio: mean(n>>1) / mean(random)")
    ax2.set_title("Relative advantage of n+(n>>1)")
    ax2.axhline(1.0, color="gray", linestyle="--", alpha=0.5)
    ax2.grid(True, alpha=0.3)
    ax2.set_xscale("log", base=2)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp005_scaling.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp005_scaling.png'}")
    print("\n  Interpretation:")
    print("  - If 'Ratio' is stable across bit widths → the effect is scale-invariant.")
    print("  - If 'Gap' grows with bit width → the effect amplifies at larger scales.")
    print("  - If consistent across 10k and 50k samples → the effect is real, not noise.")


if __name__ == "__main__":
    run()
