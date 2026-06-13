#!/usr/bin/env python3
"""
Experiment 006b: Deeper chain structure analysis.

The marginal GPK probabilities are nearly identical across ensembles (~0.25/0.50/0.25).
So the mechanism is NOT that structured transforms produce more propagate states globally.

The mechanism must be in the SPATIAL CORRELATION: structured transforms create
runs of consecutive propagate states that are longer than geometric, even though
the marginal probability is the same.

This experiment directly measures:
  1. Run-length distribution of consecutive propagate states
  2. Maximum propagate run per addition (the "highway length")
  3. Carry chain length distribution (actual chains, not just P-runs)
  4. Joint probability: P(run of k or more P states exists | generate at start)

The key insight: it's not P(P) that matters, it's the autocorrelation of P states.
"""

import sys
import random as pyrandom
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
import matplotlib.pyplot as plt

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BIT_WIDTH = 64
COUNT = 100_000
SEED = 42


def reverse_bits(n: int, width: int) -> int:
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def rotate_bits(n: int, k: int, width: int) -> int:
    k = k % width
    mask = (1 << width) - 1
    return ((n << k) | (n >> (width - k))) & mask


def gray_code(n: int) -> int:
    return n ^ (n >> 1)


def analyze_ensemble(operands_a, operands_b, bit_width):
    """Analyze propagate run structure and actual carry chains."""
    max_p_runs = []       # Maximum P-run length per addition.
    all_p_runs = []       # All P-run lengths.
    all_chains = []       # All actual carry chain lengths (G followed by P-run).
    max_chains = []       # Maximum carry chain per addition.

    for a, b in zip(operands_a, operands_b):
        # Compute per-bit states: G=1, P=2, K=0.
        states = np.zeros(bit_width, dtype=np.int8)
        for i in range(bit_width):
            ai = (a >> i) & 1
            bi = (b >> i) & 1
            if ai == 1 and bi == 1:
                states[i] = 1  # G
            elif ai != bi:
                states[i] = 2  # P
            # else: K (stays 0)

        # Measure propagate runs.
        max_run = 0
        current_run = 0
        for i in range(bit_width):
            if states[i] == 2:
                current_run += 1
            else:
                if current_run > 0:
                    all_p_runs.append(current_run)
                    max_run = max(max_run, current_run)
                current_run = 0
        if current_run > 0:
            all_p_runs.append(current_run)
            max_run = max(max_run, current_run)
        max_p_runs.append(max_run)

        # Measure actual carry chains: G at position i, then count consecutive P.
        max_chain = 0
        i = 0
        while i < bit_width:
            if states[i] == 1:  # Generate
                chain_len = 0
                j = i + 1
                while j < bit_width and states[j] == 2:
                    chain_len += 1
                    j += 1
                all_chains.append(chain_len)
                max_chain = max(max_chain, chain_len)
                i = j
            else:
                i += 1
        max_chains.append(max_chain)

    return {
        "max_p_runs": np.array(max_p_runs),
        "all_p_runs": np.array(all_p_runs),
        "all_chains": np.array(all_chains),
        "max_chains": np.array(max_chains),
    }


def run():
    print("=" * 70)
    print("Experiment 006b: Propagate run structure & chain analysis")
    print(f"  bit_width={BIT_WIDTH}, count={COUNT}, seed={SEED}")
    print("=" * 70)
    print()

    rng = pyrandom.Random(SEED)
    upper = (1 << BIT_WIDTH) - 1
    operands = [rng.randint(0, upper) for _ in range(COUNT)]
    rand_b = [rng.randint(0, upper) for _ in range(COUNT)]

    ensembles = {
        "random": rand_b,
        "n >> 1": [n >> 1 for n in operands],
        "rotate(1)": [rotate_bits(n, 1, BIT_WIDTH) for n in operands],
        "gray(n)": [gray_code(n) for n in operands],
        "reverse": [reverse_bits(n, BIT_WIDTH) for n in operands],
    }

    all_results = {}

    print(f"{'Ensemble':<12} {'MeanMaxPRun':>12} {'MeanMaxChain':>13} "
          f"{'MeanChain':>10} {'P(chain≥5)':>11} {'P(chain≥10)':>12}")
    print("-" * 75)

    for name, b_values in ensembles.items():
        stats = analyze_ensemble(operands, b_values, BIT_WIDTH)
        all_results[name] = stats

        chains = stats["all_chains"]
        print(f"{name:<12} {stats['max_p_runs'].mean():>12.3f} "
              f"{stats['max_chains'].mean():>13.3f} "
              f"{chains.mean():>10.3f} "
              f"{np.mean(chains >= 5):>11.4f} "
              f"{np.mean(chains >= 10):>12.4f}")

    # --- Plots ---
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    colors = {"random": "#457b9d", "n >> 1": "#e63946", "rotate(1)": "#2a9d8f",
              "gray(n)": "#e9c46a", "reverse": "#264653"}

    # Plot 1: Max P-run distribution.
    ax = axes[0, 0]
    for name, stats in all_results.items():
        vals = stats["max_p_runs"]
        bins = np.arange(0, 35)
        hist, _ = np.histogram(vals, bins=bins, density=True)
        ax.plot(bins[:-1], hist, linewidth=2, color=colors[name], label=name)
    ax.set_xlabel("Maximum propagate run length")
    ax.set_ylabel("Density")
    ax.set_title("Distribution of longest propagate highway per addition")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # Plot 2: Max chain distribution.
    ax = axes[0, 1]
    for name, stats in all_results.items():
        vals = stats["max_chains"]
        bins = np.arange(0, 35)
        hist, _ = np.histogram(vals, bins=bins, density=True)
        ax.plot(bins[:-1], hist, linewidth=2, color=colors[name], label=name)
    ax.set_xlabel("Maximum carry chain length")
    ax.set_ylabel("Density")
    ax.set_title("Distribution of longest carry chain per addition")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # Plot 3: Chain survival curve (log scale).
    ax = axes[1, 0]
    max_L = 30
    Ls = np.arange(0, max_L + 1)
    # Geometric baseline.
    ax.semilogy(Ls, 0.5 ** Ls, "k--", linewidth=2, label="geometric(1/2)")
    for name, stats in all_results.items():
        chains = stats["all_chains"]
        survival = np.array([np.mean(chains >= L) for L in Ls])
        ax.semilogy(Ls, survival + 1e-10, linewidth=2, color=colors[name], label=name)
    ax.set_xlabel("Chain length L")
    ax.set_ylabel("P(chain ≥ L)")
    ax.set_title("Chain length survival (vs geometric baseline)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-5, 1.1)

    # Plot 4: P-run survival curve.
    ax = axes[1, 1]
    ax.semilogy(Ls, 0.5 ** Ls, "k--", linewidth=2, label="geometric(1/2)")
    for name, stats in all_results.items():
        runs = stats["all_p_runs"]
        survival = np.array([np.mean(runs >= L) for L in Ls])
        ax.semilogy(Ls, survival + 1e-10, linewidth=2, color=colors[name], label=name)
    ax.set_xlabel("Propagate run length L")
    ax.set_ylabel("P(P-run ≥ L)")
    ax.set_title("Propagate run survival (vs geometric baseline)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-5, 1.1)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp006b_chain_structure.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp006b_chain_structure.png'}")

    # --- Tail analysis ---
    print("\n" + "=" * 70)
    print("TAIL ANALYSIS: How much heavier are the tails?")
    print("=" * 70)
    print()
    print("Geometric(1/2) prediction: P(chain >= 10) = 0.5^10 = 0.000977")
    print()
    for name, stats in all_results.items():
        chains = stats["all_chains"]
        p10 = np.mean(chains >= 10)
        p15 = np.mean(chains >= 15)
        ratio_10 = p10 / (0.5**10) if p10 > 0 else 0
        print(f"  {name:<12}: P(≥10)={p10:.6f} ({ratio_10:.1f}× geometric)  "
              f"P(≥15)={p15:.6f}")

    print()
    print("KEY INSIGHT:")
    print("  The marginal P(P) ≈ 0.50 for all ensembles.")
    print("  The difference is in SPATIAL CORRELATION of P states.")
    print("  Structured transforms create longer P-runs (highways),")
    print("  even with the same marginal probability.")
    print("  The max-chain statistic picks up the TAIL of this distribution,")
    print("  which is where the ensembles diverge most strongly.")


if __name__ == "__main__":
    run()
