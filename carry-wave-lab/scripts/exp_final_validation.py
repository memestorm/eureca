#!/usr/bin/env python3
"""
Final validation pass for the carry-active components paper.

Task 1: Popcount-controlled reverse-bit experiment
Task 2: Baseline exponential model comparison
Task 5: Terminology cleanup patch list
"""

import sys
import random as pyrandom
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from carrywave import simulate_addition, compute_metrics
from carrywave.analysis import compute_ensemble_stats, tail_slope, survival_curve

OUTPUT_DIR_REV = Path(__file__).resolve().parent.parent / "output" / "reverse_popcount_control"
OUTPUT_DIR_NOTES = Path(__file__).resolve().parent.parent / "output" / "paper_notes"
OUTPUT_DIR_FINAL = Path(__file__).resolve().parent.parent / "output"

SEED = 42
BIT_WIDTH = 64


def reverse_bits(n: int, width: int) -> int:
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def generate_fixed_popcount(bit_width: int, popcount: int, count: int, seed: int) -> list:
    """Generate random integers of exactly `bit_width` bits with fixed popcount."""
    rng = pyrandom.Random(seed)
    results = []
    positions = list(range(bit_width))
    while len(results) < count:
        # Choose exactly `popcount` bit positions to set.
        chosen = rng.sample(positions, popcount)
        n = 0
        for pos in chosen:
            n |= (1 << pos)
        results.append(n)
    return results


def compute_gpk_field(a: int, b: int, bit_width: int) -> np.ndarray:
    field = np.zeros(bit_width, dtype=np.int8)
    for i in range(bit_width):
        ai = (a >> i) & 1
        bi = (b >> i) & 1
        if ai == 1 and bi == 1:
            field[i] = 1
        elif ai != bi:
            field[i] = 2
    return field


def max_component_from_field(field: np.ndarray) -> int:
    max_span = 0
    current = 0
    for v in field:
        if v > 0:
            current += 1
        else:
            max_span = max(max_span, current)
            current = 0
    return max(max_span, current)


# =============================================================================
# TASK 1: Popcount-controlled reverse-bit experiment
# =============================================================================
def task1_popcount_control():
    print("=" * 70)
    print("TASK 1: Popcount-Controlled Reverse-Bit Experiment")
    print("=" * 70)
    print()

    OUTPUT_DIR_REV.mkdir(parents=True, exist_ok=True)

    popcounts = [24, 28, 32, 36, 40, 44, 48]
    n_samples = 20_000

    results = {}

    print(f"  bit_width={BIT_WIDTH}, samples_per_popcount={n_samples}")
    print()
    print(f"{'Popcount':>8} {'Ensemble':<10} {'Mean':>7} {'Std':>6} "
          f"{'Slope':>7} {'P(≥20)':>8} {'P(≥30)':>8} {'P(≥40)':>8}")
    print("-" * 72)

    for pc in popcounts:
        numbers = generate_fixed_popcount(BIT_WIDTH, pc, n_samples, seed=SEED + pc)

        # Random baseline: n + random_partner (same popcount for partner).
        rand_partners = generate_fixed_popcount(BIT_WIDTH, pc, n_samples, seed=SEED + pc + 100)
        rand_maxes = np.zeros(n_samples, dtype=np.int32)
        for i in range(n_samples):
            trace = simulate_addition(numbers[i], rand_partners[i], bit_width=BIT_WIDTH)
            rand_maxes[i] = compute_metrics(trace).global_active_component_max

        # Reverse-bit ensemble: n + reverse(n), popcount matched.
        rev_maxes = np.zeros(n_samples, dtype=np.int32)
        for i in range(n_samples):
            rev = reverse_bits(numbers[i], BIT_WIDTH)
            trace = simulate_addition(numbers[i], rev, bit_width=BIT_WIDTH)
            rev_maxes[i] = compute_metrics(trace).global_active_component_max

        rand_sl = tail_slope(rand_maxes, L_min=5, L_max=40)
        rev_sl = tail_slope(rev_maxes, L_min=5, L_max=40)

        results[pc] = {
            "rand_maxes": rand_maxes,
            "rev_maxes": rev_maxes,
            "rand_mean": float(rand_maxes.mean()),
            "rev_mean": float(rev_maxes.mean()),
            "rand_slope": rand_sl,
            "rev_slope": rev_sl,
        }

        print(f"{pc:>8} {'random':<10} {rand_maxes.mean():>7.3f} {rand_maxes.std():>6.3f} "
              f"{rand_sl:>7.4f} {np.mean(rand_maxes>=20):>8.5f} "
              f"{np.mean(rand_maxes>=30):>8.5f} {np.mean(rand_maxes>=40):>8.5f}")
        print(f"{'':<8} {'reverse':<10} {rev_maxes.mean():>7.3f} {rev_maxes.std():>6.3f} "
              f"{rev_sl:>7.4f} {np.mean(rev_maxes>=20):>8.5f} "
              f"{np.mean(rev_maxes>=30):>8.5f} {np.mean(rev_maxes>=40):>8.5f}")

    # --- Plots ---
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    # Plot 1: Tail slope vs popcount.
    ax = axes[0]
    pcs = popcounts
    rand_slopes = [results[pc]["rand_slope"] for pc in pcs]
    rev_slopes = [results[pc]["rev_slope"] for pc in pcs]
    ax.plot(pcs, rand_slopes, "o-", color="#457b9d", linewidth=2, markersize=7, label="random pairs")
    ax.plot(pcs, rev_slopes, "s-", color="#e63946", linewidth=2, markersize=7, label="n + reverse(n)")
    ax.set_xlabel("Popcount (fixed)")
    ax.set_ylabel("Tail slope (log-linear fit)")
    ax.set_title("Tail slope vs popcount")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Plot 2: P(≥30) vs popcount.
    ax = axes[1]
    rand_p30 = [np.mean(results[pc]["rand_maxes"] >= 30) for pc in pcs]
    rev_p30 = [np.mean(results[pc]["rev_maxes"] >= 30) for pc in pcs]
    ax.semilogy(pcs, np.array(rand_p30) + 1e-6, "o-", color="#457b9d", linewidth=2, markersize=7, label="random")
    ax.semilogy(pcs, np.array(rev_p30) + 1e-6, "s-", color="#e63946", linewidth=2, markersize=7, label="reverse")
    ax.set_xlabel("Popcount (fixed)")
    ax.set_ylabel("P(max ≥ 30)")
    ax.set_title("Tail probability vs popcount")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # Plot 3: Mean vs popcount.
    ax = axes[2]
    rand_means = [results[pc]["rand_mean"] for pc in pcs]
    rev_means = [results[pc]["rev_mean"] for pc in pcs]
    ax.plot(pcs, rand_means, "o-", color="#457b9d", linewidth=2, markersize=7, label="random")
    ax.plot(pcs, rev_means, "s-", color="#e63946", linewidth=2, markersize=7, label="reverse")
    ax.set_xlabel("Popcount (fixed)")
    ax.set_ylabel("Mean max propagation")
    ax.set_title("Mean max component vs popcount")
    ax.legend()
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR_REV / "tail_slope_vs_popcount.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Survival curves at popcount 32 and 40.
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, pc in zip(axes, [32, 40]):
        Ls = np.arange(0, 50)
        rand_surv = np.array([np.mean(results[pc]["rand_maxes"] >= L) for L in Ls])
        rev_surv = np.array([np.mean(results[pc]["rev_maxes"] >= L) for L in Ls])
        ax.semilogy(Ls, rand_surv + 1e-6, linewidth=2, color="#457b9d", label="random (matched pc)")
        ax.semilogy(Ls, rev_surv + 1e-6, linewidth=2, color="#e63946", label="n + reverse(n)")
        ax.set_xlabel("Max propagation L")
        ax.set_ylabel("P(max ≥ L)")
        ax.set_title(f"Survival curves at popcount={pc}")
        ax.legend()
        ax.grid(True, alpha=0.3)
        ax.set_ylim(1e-4, 1.1)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR_REV / "tail_probability_vs_popcount.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print()
    print(f"  Plots saved to {OUTPUT_DIR_REV}/")
    print()

    # --- Conclusion ---
    print("  CONCLUSION:")
    # Check: at matched popcount, do reverse and random converge?
    diffs_slope = [results[pc]["rev_slope"] - results[pc]["rand_slope"] for pc in pcs]
    diffs_mean = [results[pc]["rev_mean"] - results[pc]["rand_mean"] for pc in pcs]
    print(f"    Slope difference (reverse - random) across popcounts: {np.array(diffs_slope)}")
    print(f"    Mean difference across popcounts: "
          f"[{', '.join(f'{d:.2f}' for d in diffs_mean)}]")

    # If slopes converge after matching, it's a popcount effect.
    low_pc_diff = abs(diffs_slope[3])  # popcount 36
    high_pc_diff = abs(diffs_slope[5])  # popcount 44
    if max(abs(d) for d in diffs_slope) < 0.03:
        print("    → Slopes CONVERGE after popcount matching.")
        print("    → The reverse-bit anomaly is PRIMARILY a popcount effect.")
        return "popcount_effect"
    else:
        print("    → Slopes DO NOT fully converge.")
        print("    → There is a GENUINE structural reverse-bit effect beyond popcount.")
        return "structural_effect"


# =============================================================================
# TASK 2: Baseline exponential model
# =============================================================================
def task2_exponential_baseline():
    print()
    print("=" * 70)
    print("TASK 2: Theoretical Exponential Baseline")
    print("=" * 70)
    print()

    # Theory: for iid random bits, P(G)=1/4, P(P)=1/2, P(K)=1/4.
    # P(non-K) = 3/4. A carry-active component is a geometric run of non-K sites.
    # Component length L: P(L=k) = (3/4)^k * (1/4) for k >= 0.
    # Expected component length = (3/4)/(1/4) = 3.
    # But we measure MAX component over the full bit width.
    #
    # For the MAX of n_components geometric(1/4) random variables:
    # Expected number of components in w bits ≈ w * P(K) = w/4.
    # At w=64: ~16 components.
    # Max of 16 geometric(1/4) RVs: can be computed analytically.

    p_k = 0.25  # Probability of K (termination).
    p_nonk = 0.75  # Probability of non-K (continuation).

    # P(single component length >= L) = (3/4)^L
    # P(max of n components >= L) = 1 - (1 - (3/4)^L)^n

    # Estimate n_components for width w.
    # Mean component length = p_nonk / p_k = 3.
    # Mean K-gap = p_k / p_nonk = 1/3??? No.
    # Actually: sequences of non-K followed by K.
    # Mean run of non-K = p_nonk/(1-p_nonk) = 3 (geometric with p_k).
    # But we also have single-K sites between runs.
    # Total length = mean(non-K run) + mean(K run) = 3 + 1 = 4.
    # Number of components in w bits ≈ w / 4 = 16 for w=64.

    # Empirical check.
    n_samples = 100_000
    rng = pyrandom.Random(SEED)
    upper = (1 << BIT_WIDTH) - 1

    print(f"  Theoretical model: P(K) = 1/4, component ~ geometric(1/4)")
    print(f"  Expected single-component length: mean = 3")
    print(f"  Expected components per {BIT_WIDTH}-bit addition: ≈ {BIT_WIDTH // 4}")
    print()

    # Generate empirical data.
    print(f"  Running {n_samples:,} random additions at {BIT_WIDTH} bits...")
    empirical_maxes = np.zeros(n_samples, dtype=np.int32)
    for i in range(n_samples):
        a = rng.randint(0, upper)
        b = rng.randint(0, upper)
        trace = simulate_addition(a, b, bit_width=BIT_WIDTH)
        empirical_maxes[i] = compute_metrics(trace).global_active_component_max

    print(f"  Empirical mean max component: {empirical_maxes.mean():.3f}")
    print(f"  Empirical std: {empirical_maxes.std():.3f}")
    print()

    # Theoretical survival curve for max component.
    # P(max >= L) = 1 - P(all components < L)
    # ≈ 1 - (1 - P(single component >= L))^n_components
    # P(single >= L) = (3/4)^L
    # n_components ≈ w / (mean_component + 1) ≈ 64 / 4 = 16

    # But this is for ONE addition. The max component from field of width w
    # is actually the max of all non-K runs. For a Bernoulli(3/4) sequence
    # of length 64, the expected longest run is:
    # E[max run] ≈ log(w) / log(1/p_nonk) = log(64) / log(4/3)
    #           ≈ 4.16 / 0.288 ≈ 14.4
    # This is for the longest run of successes in Bernoulli trials.
    # Actually formula: E[max] ≈ log(w * p_k) / (-log(p_nonk))
    #                          = log(64 * 0.25) / (-log(0.75))
    #                          = log(16) / 0.2877
    #                          = 2.773 / 0.2877 ≈ 9.6

    import math
    theoretical_mean_max = math.log(BIT_WIDTH * p_k) / (-math.log(p_nonk))
    print(f"  Theoretical E[max component] (longest Bernoulli run):")
    print(f"    ≈ log(w × P(K)) / (-log(P(non-K)))")
    print(f"    = log({BIT_WIDTH} × {p_k}) / (-log({p_nonk}))")
    print(f"    = {math.log(BIT_WIDTH * p_k):.4f} / {-math.log(p_nonk):.4f}")
    print(f"    ≈ {theoretical_mean_max:.2f}")
    print(f"  Empirical: {empirical_maxes.mean():.2f}")
    print()

    # Survival curve comparison.
    Ls = np.arange(0, 40)
    empirical_surv = np.array([np.mean(empirical_maxes >= L) for L in Ls])

    # Theoretical: P(max >= L) ≈ 1 - (1 - (3/4)^L)^(w/4)
    # More precisely: longest run in Bernoulli sequence.
    # Using inclusion-exclusion for n overlapping windows of length L:
    # n_windows = w - L + 1
    # P(max >= L) ≈ 1 - (1 - p_nonk^L)^(n_windows * correction)
    # The correction for overlapping windows is complex. Use simple bound:
    n_windows = BIT_WIDTH  # Conservative.
    theoretical_surv = np.array([1 - (1 - p_nonk**L)**n_windows for L in Ls])

    # Better: use the Erdos-Renyi result.
    # P(max run >= L) ≈ 1 - exp(-w * p_k * p_nonk^L)  (Poisson approximation)
    poisson_surv = np.array([1 - np.exp(-BIT_WIDTH * p_k * p_nonk**L) for L in Ls])

    # Plot.
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.semilogy(Ls, empirical_surv + 1e-6, "o-", color="#e63946", linewidth=2,
                markersize=5, label=f"Empirical (N={n_samples:,})")
    ax.semilogy(Ls, poisson_surv + 1e-6, "--", color="#457b9d", linewidth=2,
                label="Poisson approx: 1 - exp(-w·P(K)·P(¬K)^L)")
    ax.semilogy(Ls, p_nonk**Ls, ":", color="#264653", linewidth=2,
                label="Single component: (3/4)^L")
    ax.set_xlabel("Max component length L")
    ax.set_ylabel("P(max ≥ L)")
    ax.set_title("Random baseline: empirical vs theoretical tail")
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-5, 1.1)
    plt.tight_layout()
    fig.savefig(OUTPUT_DIR_FINAL / "random_tail_vs_theory.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Fit empirical slope.
    emp_slope = tail_slope(empirical_maxes, L_min=5, L_max=30)
    # Theoretical slope from Poisson model:
    # log P(max >= L) ≈ log(1 - exp(-c * q^L)) ≈ -c * q^L for small c*q^L
    # For large L: log P ≈ log(c) + L * log(q) = log(w*P(K)) + L*log(P(¬K))
    theory_slope = math.log(p_nonk)

    print(f"  Tail slopes:")
    print(f"    Empirical (fit to data):     {emp_slope:.4f}")
    print(f"    Theoretical log(P(¬K)):      {theory_slope:.4f} = log(3/4)")
    print(f"    Note: empirical is steeper because max-of-many effect")
    print(f"    attenuates the geometric tail at shorter L.")
    print()
    print(f"  Plot saved: {OUTPUT_DIR_FINAL / 'random_tail_vs_theory.png'}")
    print()

    return {
        "empirical_mean": float(empirical_maxes.mean()),
        "theoretical_mean": theoretical_mean_max,
        "empirical_slope": emp_slope,
        "theoretical_slope": theory_slope,
    }


# =============================================================================
# TASK 5: Terminology patch list
# =============================================================================
def task5_terminology():
    print()
    print("=" * 70)
    print("TASK 5: Terminology Cleanup Patch List")
    print("=" * 70)
    print()

    paper_path = Path(__file__).resolve().parent.parent / "paper" / "draft_v2.md"
    content = paper_path.read_text()

    patches = []

    # 1. c[i+1] → c_{i+1}
    if "c[i+1]" in content:
        patches.append(("c[i+1]", "c_{i+1}"))
    if "g[i]" in content:
        patches.append(("g[i]", "g_i"))
    if "p[i]" in content:
        patches.append(("p[i]", "p_i"))
    if "c[i]" in content and "c[i+1]" not in content.split("c[i]")[0][-10:]:
        patches.append(("c[i]", "c_i"))

    # 2. Exponential fit wording.
    old_phrase = "exponential fit to log P(max ≥ L) vs L"
    new_phrase = "linear fit to log P(max ≥ L) versus L"
    if old_phrase in content:
        patches.append((old_phrase, new_phrase))
    # Also check variants.
    old2 = "Tail slope: exponential fit to log P(max ≥ L) vs L"
    new2 = "Tail slope: linear fit to log P(max ≥ L) versus L"
    if old2 in content:
        patches.append((old2, new2))

    print("  Recommended patches for paper/draft_v2.md:")
    print()
    if patches:
        for old, new in patches:
            occurrences = content.count(old)
            print(f"    Replace: \"{old}\"")
            print(f"    With:    \"{new}\"")
            print(f"    Occurrences: {occurrences}")
            print()
    else:
        print("    No patches needed.")

    return patches


# =============================================================================
# Main
# =============================================================================
def main():
    OUTPUT_DIR_REV.mkdir(parents=True, exist_ok=True)
    OUTPUT_DIR_NOTES.mkdir(parents=True, exist_ok=True)

    # Task 1
    conclusion_t1 = task1_popcount_control()

    # Task 2
    baseline_results = task2_exponential_baseline()

    # Task 5
    patches = task5_terminology()

    # Final verdict.
    print()
    print("=" * 70)
    print("FINAL VALIDATION SUMMARY")
    print("=" * 70)
    print()
    print(f"  Task 1 (Popcount control): {conclusion_t1}")
    print(f"  Task 2 (Baseline model): theoretical ≈ {baseline_results['theoretical_mean']:.1f}, "
          f"empirical = {baseline_results['empirical_mean']:.1f}")
    print(f"  Task 5 (Patches): {len(patches)} recommended changes")
    print()


if __name__ == "__main__":
    main()
