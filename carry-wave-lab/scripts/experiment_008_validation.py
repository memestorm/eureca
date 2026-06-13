#!/usr/bin/env python3
"""
Experiment 008: Validation suite for the carry-active component claim.

Checklist:
  1. Repeat at widths 16, 32, 64, 128, 256.
  2. Increase N for reverse_bits to confirm heavy tail.
  3. Report bootstrap confidence intervals.
  4. Shuffled control: randomly permute G/P/K positions, recompute components.
  5. Block-shuffled control: permute in blocks of 4, preserve local correlations.
  6. Verify dynamic simulator against analytic recurrence c[i+1] = g[i] | (p[i] & c[i]).

The shuffled control is the decisive test: if the effect disappears after
shuffling (preserving marginal counts but destroying spatial structure),
we have proven the claim is about spatial organisation.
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


def rotate_bits(n: int, k: int, width: int) -> int:
    k = k % width
    mask = (1 << width) - 1
    return ((n << k) | (n >> (width - k))) & mask


def gray_code(n: int) -> int:
    return n ^ (n >> 1)


def reverse_bits(n: int, width: int) -> int:
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def compute_gpk_field(a: int, b: int, bit_width: int) -> np.ndarray:
    """Compute the GPK field: 0=K, 1=G, 2=P."""
    field = np.zeros(bit_width, dtype=np.int8)
    for i in range(bit_width):
        ai = (a >> i) & 1
        bi = (b >> i) & 1
        if ai == 1 and bi == 1:
            field[i] = 1  # G
        elif ai != bi:
            field[i] = 2  # P
        # else: K (0)
    return field


def max_component_span(field: np.ndarray) -> int:
    """Max carry-active component span (longest (G|P)* run)."""
    max_span = 0
    current = 0
    for v in field:
        if v > 0:  # G or P
            current += 1
        else:
            max_span = max(max_span, current)
            current = 0
    max_span = max(max_span, current)
    return max_span


def analytic_max_carry(field: np.ndarray) -> int:
    """Compute max carry propagation directly from recurrence.

    c[i+1] = g[i] | (p[i] & c[i])

    For each starting G site, propagate carry analytically and measure distance.
    """
    bit_width = len(field)
    max_dist = 0
    for start in range(bit_width):
        if field[start] == 1:  # G site — carry is generated
            c = 1
            dist = 0
            for i in range(start + 1, bit_width):
                g = 1 if field[i] == 1 else 0
                p = 1 if field[i] == 2 else 0
                c_next = g | (p & c)
                if c_next:
                    dist += 1
                    c = c_next
                else:
                    break
            max_dist = max(max_dist, dist)
    return max_dist


def shuffle_field(field: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Randomly permute GPK positions (preserving marginal counts)."""
    shuffled = field.copy()
    rng.shuffle(shuffled)
    return shuffled


def block_shuffle_field(field: np.ndarray, block_size: int, rng: np.random.Generator) -> np.ndarray:
    """Permute in blocks (preserving local correlations within blocks)."""
    n = len(field)
    n_blocks = n // block_size
    remainder = n % block_size
    blocks = [field[i*block_size:(i+1)*block_size].copy() for i in range(n_blocks)]
    if remainder > 0:
        blocks.append(field[n_blocks*block_size:].copy())
    rng.shuffle(blocks)
    return np.concatenate(blocks)


def bootstrap_ci(data: np.ndarray, stat_fn=np.mean, n_boot: int = 1000,
                 ci: float = 0.95, seed: int = 42) -> tuple:
    """Compute bootstrap confidence interval for a statistic."""
    rng = np.random.default_rng(seed)
    stats = np.zeros(n_boot)
    for i in range(n_boot):
        sample = rng.choice(data, size=len(data), replace=True)
        stats[i] = stat_fn(sample)
    alpha = (1 - ci) / 2
    return np.quantile(stats, alpha), np.quantile(stats, 1 - alpha)


# =============================================================================
# Part 1: Multi-width validation
# =============================================================================
def run_multiwidth():
    print("=" * 70)
    print("PART 1: Multi-width validation")
    print("=" * 70)
    print()

    bit_widths = [16, 32, 64, 128, 256]
    count_by_width = {16: 50_000, 32: 50_000, 64: 20_000, 128: 10_000, 256: 5_000}

    results = {}

    print(f"{'Width':>6} {'N':>7} {'Ens':<10} {'MeanMaxComp':>12} {'MeanDynMax':>11} "
          f"{'95% CI low':>11} {'95% CI hi':>10} {'TailSlope':>10}")
    print("-" * 85)

    for bw in bit_widths:
        count = count_by_width[bw]
        rng = pyrandom.Random(SEED)
        upper = (1 << bw) - 1
        operands = [rng.randint(0, upper) for _ in range(count)]
        rand_b = [rng.randint(0, upper) for _ in range(count)]

        ensembles = {
            "random": rand_b,
            "n>>1": [n >> 1 for n in operands],
        }

        for ens_name, b_values in ensembles.items():
            comp_spans = np.zeros(count, dtype=np.int32)
            dyn_maxes = np.zeros(count, dtype=np.int32)

            for i, (a, b) in enumerate(zip(operands, b_values)):
                field = compute_gpk_field(a, b, bw)
                comp_spans[i] = max_component_span(field)
                trace = simulate_addition(a, b, bit_width=bw)
                dyn_maxes[i] = compute_metrics(trace).max_propagation_distance

            ci_lo, ci_hi = bootstrap_ci(dyn_maxes)

            # Tail slope.
            Ls = np.arange(5, min(bw, 50))
            survival = np.array([np.mean(dyn_maxes >= L) for L in Ls])
            mask = survival > 1e-4
            slope = 0.0
            if mask.sum() > 3:
                slope, _ = np.polyfit(Ls[mask].astype(float), np.log(survival[mask]), 1)

            print(f"{bw:>6} {count:>7} {ens_name:<10} {comp_spans.mean():>12.3f} "
                  f"{dyn_maxes.mean():>11.3f} {ci_lo:>11.3f} {ci_hi:>10.3f} {slope:>10.4f}")

            results[(bw, ens_name)] = {
                "comp_mean": comp_spans.mean(),
                "dyn_mean": dyn_maxes.mean(),
                "ci": (ci_lo, ci_hi),
                "slope": slope,
            }

        print()

    # Summary: ratio across widths.
    print("  Ratio (n>>1 / random) across widths:")
    for bw in bit_widths:
        r_rand = results.get((bw, "random"))
        r_shift = results.get((bw, "n>>1"))
        if r_rand and r_shift:
            ratio = r_shift["dyn_mean"] / r_rand["dyn_mean"]
            print(f"    {bw:>4} bits: ratio={ratio:.4f}")
    print()

    return results


# =============================================================================
# Part 2: Reverse_bits with larger N
# =============================================================================
def run_reverse_large_n():
    print("=" * 70)
    print("PART 2: reverse_bits with larger N (confirm heavy tail)")
    print("=" * 70)
    print()

    bw = 64
    count = 100_000
    rng = pyrandom.Random(SEED)
    upper = (1 << bw) - 1
    operands = [rng.randint(0, upper) for _ in range(count)]

    ensembles = {
        "random": [rng.randint(0, upper) for _ in range(count)],
        "n>>1": [n >> 1 for n in operands],
        "reverse": [reverse_bits(n, bw) for n in operands],
    }

    print(f"  bit_width={bw}, count={count}")
    print()

    Ls = np.arange(5, 45)
    fig, ax = plt.subplots(figsize=(10, 6))
    colors = {"random": "#457b9d", "n>>1": "#e63946", "reverse": "#264653"}

    for ens_name, b_values in ensembles.items():
        dyn_maxes = np.zeros(count, dtype=np.int32)
        for i, (a, b) in enumerate(zip(operands, b_values)):
            trace = simulate_addition(a, b, bit_width=bw)
            dyn_maxes[i] = compute_metrics(trace).max_propagation_distance

        ci_lo, ci_hi = bootstrap_ci(dyn_maxes)
        survival = np.array([np.mean(dyn_maxes >= L) for L in Ls])
        mask = survival > 1e-5
        slope = 0.0
        if mask.sum() > 3:
            slope, _ = np.polyfit(Ls[mask].astype(float), np.log(survival[mask] + 1e-10), 1)

        print(f"  {ens_name:<10}: mean={dyn_maxes.mean():.3f}  "
              f"CI=[{ci_lo:.3f}, {ci_hi:.3f}]  slope={slope:.4f}  "
              f"P(≥20)={np.mean(dyn_maxes>=20):.6f}  P(≥30)={np.mean(dyn_maxes>=30):.6f}")

        ax.semilogy(Ls, survival + 1e-10, linewidth=2, color=colors[ens_name], label=ens_name)

    ax.set_xlabel("Max propagation distance L")
    ax.set_ylabel("P(dynamic max ≥ L)")
    ax.set_title(f"Tail comparison (N={count:,}, {bw}-bit)")
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-5, 1.1)
    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp008_reverse_large_n.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp008_reverse_large_n.png'}")
    print()


# =============================================================================
# Part 3: Shuffled controls (the decisive test)
# =============================================================================
def run_shuffled_controls():
    print("=" * 70)
    print("PART 3: Shuffled controls (decisive spatial organisation test)")
    print("=" * 70)
    print()

    bw = 64
    count = 30_000
    rng_py = pyrandom.Random(SEED)
    rng_np = np.random.default_rng(SEED)
    upper = (1 << bw) - 1
    operands = [rng_py.randint(0, upper) for _ in range(count)]

    ensembles = {
        "random": [rng_py.randint(0, upper) for _ in range(count)],
        "n>>1": [n >> 1 for n in operands],
        "gray(n)": [gray_code(n) for n in operands],
    }

    print(f"  bit_width={bw}, count={count}")
    print()
    print("  For each ensemble, we compare:")
    print("    - Original: actual GPK field from structured operands")
    print("    - Shuffled: same G/P/K counts, randomly permuted positions")
    print("    - Block-shuffled: permuted in blocks of 4")
    print()

    print(f"{'Ensemble':<12} {'Variant':<14} {'MeanMaxComp':>12} {'MeanAnalytic':>13} "
          f"{'TailSlope':>10}")
    print("-" * 65)

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    colors_orig = {"random": "#457b9d", "n>>1": "#e63946", "gray(n)": "#e9c46a"}
    Ls = np.arange(0, 40)

    for ax_idx, (ens_name, b_values) in enumerate(ensembles.items()):
        ax = axes[ax_idx]
        variants = {}

        for variant_name in ["original", "shuffled", "block-4"]:
            comp_spans = np.zeros(count, dtype=np.int32)
            analytic_maxes = np.zeros(count, dtype=np.int32)

            for i, (a, b) in enumerate(zip(operands, b_values)):
                field = compute_gpk_field(a, b, bw)

                if variant_name == "shuffled":
                    field = shuffle_field(field, rng_np)
                elif variant_name == "block-4":
                    field = block_shuffle_field(field, 4, rng_np)

                comp_spans[i] = max_component_span(field)
                analytic_maxes[i] = analytic_max_carry(field)

            # Tail slope.
            survival = np.array([np.mean(analytic_maxes >= L) for L in Ls])
            mask = survival > 1e-4
            slope = 0.0
            if mask.sum() > 3:
                slope, _ = np.polyfit(Ls[mask].astype(float), np.log(survival[mask]), 1)

            print(f"{ens_name:<12} {variant_name:<14} {comp_spans.mean():>12.3f} "
                  f"{analytic_maxes.mean():>13.3f} {slope:>10.4f}")

            variants[variant_name] = analytic_maxes

            # Plot survival.
            ls = {"original": "-", "shuffled": "--", "block-4": ":"}
            ax.semilogy(Ls, survival + 1e-10, ls[variant_name], linewidth=2,
                        color=colors_orig[ens_name],
                        label=variant_name, alpha=0.9 if variant_name == "original" else 0.7)

        ax.set_xlabel("Max carry propagation L")
        ax.set_ylabel("P(max ≥ L)")
        ax.set_title(f"{ens_name}")
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
        ax.set_ylim(1e-4, 1.1)
        print()

    plt.suptitle("Shuffled controls: original vs permuted GPK fields", fontsize=11, y=1.02)
    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp008_shuffled_controls.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Plot saved: {OUTPUT_DIR / 'exp008_shuffled_controls.png'}")
    print()


# =============================================================================
# Part 4: Verify dynamic simulator against analytic recurrence
# =============================================================================
def run_verification():
    print("=" * 70)
    print("PART 4: Verify simulator against analytic recurrence")
    print("=" * 70)
    print()

    bw = 64
    count = 10_000
    rng = pyrandom.Random(SEED + 1)
    upper = (1 << bw) - 1
    mismatches = 0

    for _ in range(count):
        a = rng.randint(0, upper)
        b = rng.randint(0, upper)

        # Dynamic simulator.
        trace = simulate_addition(a, b, bit_width=bw)
        dyn_max = compute_metrics(trace).max_propagation_distance

        # Analytic recurrence.
        field = compute_gpk_field(a, b, bw)
        analytic_max = analytic_max_carry(field)

        if dyn_max != analytic_max:
            mismatches += 1

    match_rate = (count - mismatches) / count * 100
    print(f"  Tested {count} random additions at {bw} bits.")
    print(f"  Matches: {count - mismatches}/{count} ({match_rate:.1f}%)")
    if mismatches > 0:
        print(f"  WARNING: {mismatches} mismatches detected!")
        print("  This may indicate a simulator bug or a boundary condition difference.")
    else:
        print("  ✓ Perfect agreement between dynamic simulator and analytic recurrence.")
    print()


# =============================================================================
# Main
# =============================================================================
def main():
    run_verification()
    run_multiwidth()
    run_reverse_large_n()
    run_shuffled_controls()

    print("=" * 70)
    print("EXPERIMENT 008 COMPLETE")
    print("=" * 70)
    print()
    print("Key questions answered:")
    print("  1. Does the effect persist across widths 16–256? → See Part 1")
    print("  2. Is the reverse_bits tail real? → See Part 2")
    print("  3. Is it spatial organisation, not marginals? → See Part 3 (shuffled)")
    print("  4. Is the simulator correct? → See Part 4")


if __name__ == "__main__":
    main()
