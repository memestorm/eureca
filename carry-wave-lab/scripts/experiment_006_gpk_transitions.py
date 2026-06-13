#!/usr/bin/env python3
"""
Experiment 006: Generate/Propagate/Kill transition probabilities.

For each ensemble, compute:
  - P(G), P(P), P(K)  — marginal probabilities at each bit position
  - P(P at i+1 | P at i)  — conditional propagate continuation
  - P(P at i+1 | G at i)  — conditional propagate after generation
  - Empirical chain length survival: P(chain length >= L)

This is the mechanistic experiment: if structured transforms increase
conditional propagate probabilities, we have the causal explanation for
heavier-tailed carry chains.

For random independent bits:
  P(G) = P(a=1, b=1) = 1/4
  P(P) = P(a!=b)      = 1/2
  P(K) = P(a=0, b=0)  = 1/4

  And with independent bits, P(P|P) = P(P) = 1/2.
  So random chain lengths are geometric with parameter 1/2.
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
COUNT = 50_000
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


def compute_gpk_stats(operands_a, operands_b, bit_width):
    """Compute GPK statistics for an ensemble of (a, b) pairs.

    Returns dict with:
      - P_G, P_P, P_K: marginal probabilities
      - P_P_given_P: P(propagate at i+1 | propagate at i)
      - P_P_given_G: P(propagate at i+1 | generate at i)
      - chain_lengths: list of all observed carry chain lengths
    """
    total_cells = 0
    count_G = 0
    count_P = 0
    count_K = 0

    # Conditional counts.
    count_P_after_P = 0  # Number of positions where P at i AND P at i+1.
    count_P_positions = 0  # Number of positions where P at i (and i+1 exists).
    count_P_after_G = 0  # Number of positions where G at i AND P at i+1.
    count_G_positions = 0  # Number of G positions (and i+1 exists).

    chain_lengths = []

    for a, b in zip(operands_a, operands_b):
        # Compute per-bit GPK states.
        # G[i] = 1 if both bits are 1
        # P[i] = 1 if bits differ (XOR)
        # K[i] = 1 if both bits are 0
        states = np.zeros(bit_width, dtype=np.int8)  # 0=K, 1=G, 2=P
        for i in range(bit_width):
            ai = (a >> i) & 1
            bi = (b >> i) & 1
            if ai == 1 and bi == 1:
                states[i] = 1  # Generate
            elif ai != bi:
                states[i] = 2  # Propagate
            else:
                states[i] = 0  # Kill

        total_cells += bit_width
        count_G += np.sum(states == 1)
        count_P += np.sum(states == 2)
        count_K += np.sum(states == 0)

        # Conditional probabilities (looking at adjacent positions).
        for i in range(bit_width - 1):
            if states[i] == 2:  # P at position i
                count_P_positions += 1
                if states[i + 1] == 2:
                    count_P_after_P += 1
            if states[i] == 1:  # G at position i
                count_G_positions += 1
                if states[i + 1] == 2:
                    count_P_after_G += 1

        # Measure chain lengths: a chain starts at G, continues through P.
        i = 0
        while i < bit_width:
            if states[i] == 1:  # Generate
                length = 0
                j = i + 1
                while j < bit_width and states[j] == 2:
                    length += 1
                    j += 1
                chain_lengths.append(length)
                i = j
            else:
                i += 1

    P_G = count_G / total_cells
    P_P = count_P / total_cells
    P_K = count_K / total_cells
    P_P_given_P = count_P_after_P / count_P_positions if count_P_positions > 0 else 0
    P_P_given_G = count_P_after_G / count_G_positions if count_G_positions > 0 else 0

    return {
        "P_G": P_G,
        "P_P": P_P,
        "P_K": P_K,
        "P_P_given_P": P_P_given_P,
        "P_P_given_G": P_P_given_G,
        "chain_lengths": chain_lengths,
        "count_G_positions": count_G_positions,
        "count_P_positions": count_P_positions,
    }


def run():
    print("=" * 70)
    print("Experiment 006: Generate/Propagate/Kill transition probabilities")
    print(f"  bit_width={BIT_WIDTH}, count={COUNT}, seed={SEED}")
    print("=" * 70)
    print()
    print("Theoretical baseline (independent random bits):")
    print("  P(G)=0.2500  P(P)=0.5000  P(K)=0.2500")
    print("  P(P|P)=0.5000  P(P|G)=0.5000")
    print("  Chain lengths: geometric(1/2), mean=1.0")
    print()

    # Generate operands.
    rng = pyrandom.Random(SEED)
    upper = (1 << BIT_WIDTH) - 1
    operands = [rng.randint(0, upper) for _ in range(COUNT)]
    rand_b = [rng.randint(0, upper) for _ in range(COUNT)]

    # Define ensembles.
    ensembles = {
        "random": rand_b,
        "n >> 1": [n >> 1 for n in operands],
        "rotate(1)": [rotate_bits(n, 1, BIT_WIDTH) for n in operands],
        "gray(n)": [gray_code(n) for n in operands],
        "reverse": [reverse_bits(n, BIT_WIDTH) for n in operands],
    }

    all_stats = {}
    print(f"{'Ensemble':<12} {'P(G)':>7} {'P(P)':>7} {'P(K)':>7} {'P(P|P)':>8} "
          f"{'P(P|G)':>8} {'MeanChain':>10} {'MedianCh':>9} {'P(L>=5)':>8}")
    print("-" * 90)

    for name, b_values in ensembles.items():
        stats = compute_gpk_stats(operands, b_values, BIT_WIDTH)
        all_stats[name] = stats
        chains = np.array(stats["chain_lengths"])
        mean_chain = chains.mean() if len(chains) > 0 else 0
        median_chain = np.median(chains) if len(chains) > 0 else 0
        p_ge_5 = np.mean(chains >= 5) if len(chains) > 0 else 0

        print(f"{name:<12} {stats['P_G']:>7.4f} {stats['P_P']:>7.4f} {stats['P_K']:>7.4f} "
              f"{stats['P_P_given_P']:>8.4f} {stats['P_P_given_G']:>8.4f} "
              f"{mean_chain:>10.3f} {median_chain:>9.1f} {p_ge_5:>8.4f}")

    # --- Plot 1: Survival curves with geometric baseline ---
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))

    ax = axes[0]
    max_L = 30
    Ls = np.arange(0, max_L + 1)
    # Geometric baseline: P(length >= L) = (1/2)^L
    geometric_survival = 0.5 ** Ls
    ax.semilogy(Ls, geometric_survival, "k--", linewidth=2, label="geometric(1/2) theory")

    colors = {"random": "#457b9d", "n >> 1": "#e63946", "rotate(1)": "#2a9d8f",
              "gray(n)": "#e9c46a", "reverse": "#264653"}
    for name, stats in all_stats.items():
        chains = np.array(stats["chain_lengths"])
        survival = np.array([np.mean(chains >= L) for L in Ls])
        ax.semilogy(Ls, survival + 1e-10, linewidth=2, color=colors[name], label=name)

    ax.set_xlabel("Chain length L")
    ax.set_ylabel("P(chain length ≥ L)")
    ax.set_title("Chain length survival curves")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-4, 1.1)

    # --- Plot 2: Conditional probabilities bar chart ---
    ax = axes[1]
    names = list(all_stats.keys())
    p_p_given_p = [all_stats[n]["P_P_given_P"] for n in names]
    p_p_given_g = [all_stats[n]["P_P_given_G"] for n in names]

    x = np.arange(len(names))
    w = 0.35
    bars1 = ax.bar(x - w/2, p_p_given_p, w, label="P(P|P)", color="#e63946", alpha=0.8)
    bars2 = ax.bar(x + w/2, p_p_given_g, w, label="P(P|G)", color="#457b9d", alpha=0.8)
    ax.axhline(0.5, color="gray", linestyle="--", linewidth=1, label="random theory (0.5)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=30)
    ax.set_ylabel("Conditional probability")
    ax.set_title("Propagate continuation probabilities")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3, axis="y")
    ax.set_ylim(0.3, 0.75)

    # --- Plot 3: Marginal GPK stacked bar ---
    ax = axes[2]
    p_g = [all_stats[n]["P_G"] for n in names]
    p_p = [all_stats[n]["P_P"] for n in names]
    p_k = [all_stats[n]["P_K"] for n in names]

    ax.bar(x, p_g, 0.6, label="Generate", color="#e63946", alpha=0.8)
    ax.bar(x, p_p, 0.6, bottom=p_g, label="Propagate", color="#457b9d", alpha=0.8)
    ax.bar(x, p_k, 0.6, bottom=np.array(p_g) + np.array(p_p), label="Kill", color="#264653", alpha=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(names, rotation=30)
    ax.set_ylabel("Probability")
    ax.set_title("Marginal GPK distribution")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3, axis="y")

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp006_gpk_transitions.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp006_gpk_transitions.png'}")

    # --- Key comparison ---
    print("\n" + "=" * 70)
    print("KEY COMPARISON: Conditional propagation vs random baseline")
    print("=" * 70)
    print()
    print("Random theory: P(P|P) = P(P|G) = 0.5000 (independent bits)")
    print()
    for name, stats in all_stats.items():
        excess_pp = stats["P_P_given_P"] - 0.5
        excess_pg = stats["P_P_given_G"] - 0.5
        print(f"  {name:<12}: P(P|P)={stats['P_P_given_P']:.4f} (Δ={excess_pp:+.4f})  "
              f"P(P|G)={stats['P_P_given_G']:.4f} (Δ={excess_pg:+.4f})")

    print()
    print("Interpretation:")
    print("  Δ > 0 means the transform creates 'propagate highways' —")
    print("  runs of propagate states that are longer than geometric.")
    print("  This is the causal mechanism behind heavier-tailed carry chains.")


if __name__ == "__main__":
    run()
