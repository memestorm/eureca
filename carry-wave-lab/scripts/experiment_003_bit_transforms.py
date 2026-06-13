#!/usr/bin/env python3
"""
Experiment 003: Bit transforms — compare carry-wave statistics for
various structured bit permutations of the operand.

Transforms tested:
  - n + reverse_bits(n)
  - n + rotate_bits(n, k) for k = 1..8
  - n + gray_code(n)
  - random baseline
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


def reverse_bits(n: int, width: int) -> int:
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def rotate_bits(n: int, k: int, width: int) -> int:
    """Left-rotate n by k positions within the given width."""
    k = k % width
    mask = (1 << width) - 1
    return ((n << k) | (n >> (width - k))) & mask


def gray_code(n: int) -> int:
    """Convert n to its Gray code representation."""
    return n ^ (n >> 1)


def run():
    rng = np.random.default_rng(SEED)
    upper = (1 << BIT_WIDTH) - 1
    operands = rng.integers(0, upper, size=COUNT, endpoint=True)

    results = {}

    # Random baseline.
    print(f"Bit transforms experiment: bit_width={BIT_WIDTH}, count={COUNT}")
    print()

    rand_b = rng.integers(0, upper, size=COUNT, endpoint=True)
    props = []
    for a, b in zip(operands, rand_b):
        trace = simulate_addition(int(a), int(b), bit_width=BIT_WIDTH)
        props.append(compute_metrics(trace).max_propagation_distance)
    results["random"] = np.array(props)
    print(f"  random:         mean={results['random'].mean():.2f}  std={results['random'].std():.2f}")

    # n + reverse_bits(n)
    props = []
    for n in operands:
        n = int(n)
        trace = simulate_addition(n, reverse_bits(n, BIT_WIDTH), bit_width=BIT_WIDTH)
        props.append(compute_metrics(trace).max_propagation_distance)
    results["reverse"] = np.array(props)
    print(f"  reverse_bits:   mean={results['reverse'].mean():.2f}  std={results['reverse'].std():.2f}")

    # n + gray_code(n)
    props = []
    for n in operands:
        n = int(n)
        trace = simulate_addition(n, gray_code(n), bit_width=BIT_WIDTH)
        props.append(compute_metrics(trace).max_propagation_distance)
    results["gray"] = np.array(props)
    print(f"  gray_code:      mean={results['gray'].mean():.2f}  std={results['gray'].std():.2f}")

    # n + rotate_bits(n, k) for several k values.
    rotate_means = []
    rotate_stds = []
    rotate_ks = list(range(1, 9))
    for k in rotate_ks:
        props = []
        for n in operands:
            n = int(n)
            trace = simulate_addition(n, rotate_bits(n, k, BIT_WIDTH), bit_width=BIT_WIDTH)
            props.append(compute_metrics(trace).max_propagation_distance)
        arr = np.array(props)
        rotate_means.append(arr.mean())
        rotate_stds.append(arr.std())
        results[f"rotate_{k}"] = arr
        print(f"  rotate(k={k}):    mean={arr.mean():.2f}  std={arr.std():.2f}")

    # Plot 1: Bar chart comparing transforms.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    names = ["random", "reverse", "gray"] + [f"rot_{k}" for k in rotate_ks]
    means = [results["random"].mean(), results["reverse"].mean(), results["gray"].mean()] + rotate_means
    stds = [results["random"].std(), results["reverse"].std(), results["gray"].std()] + rotate_stds

    colors = ["#457b9d"] + ["#e63946"] * 2 + ["#2a9d8f"] * len(rotate_ks)
    ax1.bar(names, means, yerr=stds, color=colors, edgecolor="#1d3557", alpha=0.8, capsize=3)
    ax1.set_ylabel("Mean max propagation distance")
    ax1.set_title("Carry chain length by bit transform")
    ax1.axhline(results["random"].mean(), color="#457b9d", linestyle="--", alpha=0.5)
    ax1.tick_params(axis="x", rotation=45)
    ax1.grid(True, alpha=0.3, axis="y")

    # Plot 2: Rotation offset curve.
    ax2.plot(rotate_ks, rotate_means, "o-", color="#2a9d8f", linewidth=2, markersize=6)
    ax2.axhline(results["random"].mean(), color="#457b9d", linestyle="--", linewidth=1.5, label="random")
    ax2.fill_between(rotate_ks,
                     np.array(rotate_means) - np.array(rotate_stds),
                     np.array(rotate_means) + np.array(rotate_stds),
                     alpha=0.15, color="#2a9d8f")
    ax2.set_xlabel("Rotation offset k")
    ax2.set_ylabel("Mean max propagation distance")
    ax2.set_title("Carry chain length vs rotation offset")
    ax2.set_xticks(rotate_ks)
    ax2.legend()
    ax2.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp003_bit_transforms.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp003_bit_transforms.png'}")


if __name__ == "__main__":
    run()
