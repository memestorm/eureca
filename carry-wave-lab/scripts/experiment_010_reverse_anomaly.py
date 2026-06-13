#!/usr/bin/env python3
"""
Experiment 010: Reverse-bit anomaly investigation.

The reverse-bits ensemble has:
  - Lower mean propagation than random (9.54 vs 9.74)
  - Heaviest tail of all ensembles (slope -0.169 vs -0.292)
  - More P(≥30) events than even n>>1

Key question: Are the extreme events coming from rare operand pairs,
or is there a distinct underlying regime?

Approach:
  1. Generate large ensemble of reverse-bit additions.
  2. Collect the top 100 longest carry-active components.
  3. Print the actual bit patterns: n, reverse(n), GPK field, component map.
  4. Look for structural patterns in the extreme cases.
  5. Compare statistics of extreme-case operands vs typical operands.
"""

import sys
import random as pyrandom
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
from carrywave import simulate_addition, compute_metrics

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BIT_WIDTH = 64
COUNT = 500_000
SEED = 42
TOP_K = 100


def reverse_bits(n: int, width: int) -> int:
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def format_gpk(a: int, b: int, width: int) -> str:
    """Format the GPK field as a readable string."""
    chars = []
    for i in range(width):
        ai = (a >> i) & 1
        bi = (b >> i) & 1
        if ai == 1 and bi == 1:
            chars.append('G')
        elif ai != bi:
            chars.append('P')
        else:
            chars.append('K')
    return ''.join(chars)


def find_longest_component(gpk: str) -> tuple:
    """Find the longest non-K run and its position."""
    max_len = 0
    max_start = 0
    current_start = -1
    current_len = 0
    for i, c in enumerate(gpk):
        if c != 'K':
            if current_start == -1:
                current_start = i
            current_len += 1
        else:
            if current_len > max_len:
                max_len = current_len
                max_start = current_start
            current_start = -1
            current_len = 0
    if current_len > max_len:
        max_len = current_len
        max_start = current_start
    return max_start, max_len


def popcount(n: int) -> int:
    return bin(n).count('1')


def longest_run_of_ones(n: int, width: int) -> int:
    """Longest consecutive run of 1-bits."""
    max_run = 0
    current = 0
    for i in range(width):
        if (n >> i) & 1:
            current += 1
            max_run = max(max_run, current)
        else:
            current = 0
    return max_run


def longest_run_of_zeros(n: int, width: int) -> int:
    """Longest consecutive run of 0-bits (excluding leading zeros)."""
    # Find MSB.
    msb = 0
    for i in range(width):
        if (n >> i) & 1:
            msb = i
    max_run = 0
    current = 0
    for i in range(msb + 1):
        if not ((n >> i) & 1):
            current += 1
            max_run = max(max_run, current)
        else:
            current = 0
    return max_run


def run():
    print("=" * 70)
    print("Experiment 010: Reverse-bit anomaly investigation")
    print(f"  bit_width={BIT_WIDTH}, count={COUNT:,}, seed={SEED}")
    print("=" * 70)
    print()

    rng = pyrandom.Random(SEED)
    upper = (1 << BIT_WIDTH) - 1

    # Collect all results.
    results = []  # (n, max_prop, gpk_string)

    print("  Running reverse-bit ensemble...")
    for i in range(COUNT):
        n = rng.randint(0, upper)
        rev = reverse_bits(n, BIT_WIDTH)
        trace = simulate_addition(n, rev, bit_width=BIT_WIDTH)
        m = compute_metrics(trace)
        results.append((n, m.global_active_component_max))
        if (i + 1) % 100_000 == 0:
            print(f"    {i+1:,} done...")

    # Sort by max propagation, take top K.
    results.sort(key=lambda x: x[1], reverse=True)
    top = results[:TOP_K]
    all_props = np.array([r[1] for r in results])

    print()
    print(f"  Distribution summary:")
    print(f"    mean={all_props.mean():.3f}  std={all_props.std():.3f}")
    print(f"    median={np.median(all_props):.0f}")
    print(f"    P(≥20)={np.mean(all_props>=20):.5f}")
    print(f"    P(≥30)={np.mean(all_props>=30):.6f}")
    print(f"    P(≥40)={np.mean(all_props>=40):.6f}")
    print(f"    P(≥50)={np.mean(all_props>=50):.6f}")
    print(f"    max={all_props.max()}")
    print()

    # --- Inspect top 100 ---
    print("=" * 70)
    print(f"TOP {TOP_K} EXTREME CASES")
    print("=" * 70)
    print()

    # Collect statistics of extreme cases.
    extreme_popcounts = []
    extreme_longest_ones = []
    extreme_longest_zeros = []
    extreme_g_counts = []
    extreme_p_counts = []
    extreme_k_counts = []

    for rank, (n, prop) in enumerate(top[:30]):  # Print top 30.
        rev = reverse_bits(n, BIT_WIDTH)
        gpk = format_gpk(n, rev, BIT_WIDTH)
        comp_start, comp_len = find_longest_component(gpk)

        # Bit pattern (show just the component region + context).
        n_bits = format(n, f'0{BIT_WIDTH}b')[::-1]  # LSB first.
        rev_bits = format(rev, f'0{BIT_WIDTH}b')[::-1]

        g_count = gpk.count('G')
        p_count = gpk.count('P')
        k_count = gpk.count('K')

        pc = popcount(n)
        lr1 = longest_run_of_ones(n, BIT_WIDTH)
        lr0 = longest_run_of_zeros(n, BIT_WIDTH)

        extreme_popcounts.append(pc)
        extreme_longest_ones.append(lr1)
        extreme_longest_zeros.append(lr0)
        extreme_g_counts.append(g_count)
        extreme_p_counts.append(p_count)
        extreme_k_counts.append(k_count)

        if rank < 20:
            print(f"  #{rank+1}: prop={prop}, popcount={pc}, "
                  f"longest_ones={lr1}, longest_zeros={lr0}")
            print(f"    GPK: G={g_count} P={p_count} K={k_count}")
            # Show the component region.
            region = gpk[comp_start:comp_start+comp_len]
            print(f"    Longest component: start={comp_start}, len={comp_len}")
            print(f"    Component: {region[:80]}")
            if comp_len > 80:
                print(f"               {region[80:]}")
            # Show bit patterns in the component region.
            print(f"    n bits:   {n_bits[comp_start:comp_start+min(comp_len,80)]}")
            print(f"    rev bits: {rev_bits[comp_start:comp_start+min(comp_len,80)]}")
            print()

    # Collect stats for remaining top 100.
    for rank, (n, prop) in enumerate(top[30:]):
        rev = reverse_bits(n, BIT_WIDTH)
        gpk = format_gpk(n, rev, BIT_WIDTH)
        pc = popcount(n)
        lr1 = longest_run_of_ones(n, BIT_WIDTH)
        lr0 = longest_run_of_zeros(n, BIT_WIDTH)
        extreme_popcounts.append(pc)
        extreme_longest_ones.append(lr1)
        extreme_longest_zeros.append(lr0)
        extreme_g_counts.append(gpk.count('G'))
        extreme_p_counts.append(gpk.count('P'))
        extreme_k_counts.append(gpk.count('K'))

    # --- Compare extreme vs typical ---
    print("=" * 70)
    print("EXTREME vs TYPICAL: operand characteristics")
    print("=" * 70)
    print()

    # Sample typical cases (prop around the median).
    median_prop = int(np.median(all_props))
    typical = [(n, p) for n, p in results if p == median_prop][:100]
    typical_popcounts = []
    typical_longest_ones = []
    typical_longest_zeros = []
    typical_g_counts = []
    typical_p_counts = []

    for n, _ in typical:
        rev = reverse_bits(n, BIT_WIDTH)
        gpk = format_gpk(n, rev, BIT_WIDTH)
        typical_popcounts.append(popcount(n))
        typical_longest_ones.append(longest_run_of_ones(n, BIT_WIDTH))
        typical_longest_zeros.append(longest_run_of_zeros(n, BIT_WIDTH))
        typical_g_counts.append(gpk.count('G'))
        typical_p_counts.append(gpk.count('P'))

    print(f"{'Metric':<25} {'Extreme (top 100)':>20} {'Typical (median)':>20}")
    print("-" * 67)
    print(f"{'popcount':<25} {np.mean(extreme_popcounts):>20.2f} {np.mean(typical_popcounts):>20.2f}")
    print(f"{'longest_run_of_ones':<25} {np.mean(extreme_longest_ones):>20.2f} {np.mean(typical_longest_ones):>20.2f}")
    print(f"{'longest_run_of_zeros':<25} {np.mean(extreme_longest_zeros):>20.2f} {np.mean(typical_longest_zeros):>20.2f}")
    print(f"{'G count':<25} {np.mean(extreme_g_counts):>20.2f} {np.mean(typical_g_counts):>20.2f}")
    print(f"{'P count':<25} {np.mean(extreme_p_counts):>20.2f} {np.mean(typical_p_counts):>20.2f}")
    print(f"{'K count':<25} {np.mean(extreme_k_counts):>20.2f} {np.mean(typical_k_counts) if typical_g_counts else 0:>20.2f}")
    print()

    # --- Key question: what makes G/P adjacent in reverse-bit extremes? ---
    print("=" * 70)
    print("PATTERN ANALYSIS: What creates long G/P corridors?")
    print("=" * 70)
    print()
    print("For n + reverse(n), bit position i has:")
    print("  a_i = bit i of n")
    print("  b_i = bit (w-1-i) of n")
    print()
    print("So:")
    print("  G at position i ⟺ bit_i(n)=1 AND bit_{w-1-i}(n)=1")
    print("  P at position i ⟺ bit_i(n) ≠ bit_{w-1-i}(n)")
    print("  K at position i ⟺ bit_i(n)=0 AND bit_{w-1-i}(n)=0")
    print()
    print("K requires BOTH bit_i and bit_{w-1-i} to be 0.")
    print("For a long component (no K), we need: for every position i in")
    print("the component, at least one of {bit_i, bit_{w-1-i}} is 1.")
    print()
    print("This means: the bit pattern of n must 'cover' the component region")
    print("from both ends. If n has a long run of 1s near the MSB, the")
    print("reverse places 1s near the LSB, and together they can cover a")
    print("wide central region.")
    print()

    # Check: do extreme cases have high popcount?
    # (More 1-bits → fewer K sites → longer components)
    print("Popcount distribution in extreme vs typical:")
    print(f"  Extreme: mean={np.mean(extreme_popcounts):.1f}, "
          f"range=[{min(extreme_popcounts)}, {max(extreme_popcounts)}]")
    print(f"  Typical: mean={np.mean(typical_popcounts):.1f}, "
          f"range=[{min(typical_popcounts)}, {max(typical_popcounts)}]")
    print()

    # The K-site count should be much lower in extremes.
    print("K-site counts:")
    print(f"  Extreme: mean={np.mean(extreme_k_counts):.1f}")
    # Compute for typical.
    typ_k = []
    for n, _ in typical:
        rev = reverse_bits(n, BIT_WIDTH)
        gpk = format_gpk(n, rev, BIT_WIDTH)
        typ_k.append(gpk.count('K'))
    print(f"  Typical: mean={np.mean(typ_k):.1f}")
    print()

    # --- Hypothesis ---
    print("=" * 70)
    print("HYPOTHESIS")
    print("=" * 70)
    print()
    print("The reverse-bit heavy tail is driven by HIGH-POPCOUNT operands.")
    print()
    print("Mechanism:")
    print("  - K at position i requires bit_i=0 AND bit_{w-1-i}=0.")
    print("  - For n + reverse(n), bit_{w-1-i} of the second operand = bit_i of n.")
    print("  - Wait — that's wrong. Let's be precise:")
    print("    Second operand b = reverse(n).")
    print("    b_i = bit_{w-1-i} of n.")
    print("  - So K at position i requires: bit_i(n)=0 AND bit_{w-1-i}(n)=0.")
    print("  - This means K requires a PAIR of symmetric positions to both be 0.")
    print("  - High-popcount n has few 0-bits, so few symmetric-0-pairs, so few K sites.")
    print("  - Fewer K sites → longer carry-active components.")
    print()
    print("But the MEAN popcount is ~32 for random 64-bit numbers.")
    print("The TAIL comes from numbers with popcount ~38-45 (rare but not extreme).")
    print("These have systematically fewer K sites and thus longer components.")
    print()
    print("Why doesn't this elevate the MEAN?")
    print("  - Most numbers have popcount near 32 → components are short.")
    print("  - Only the high-popcount tail produces long components.")
    print("  - The mean is dominated by the bulk; the tail is dominated by outliers.")
    print()
    print("This is a DISTINCT REGIME from n>>1:")
    print("  n>>1: spatial correlation creates corridors at ALL popcount levels.")
    print("  reverse: no spatial correlation, but popcount outliers create")
    print("           long K-free stretches via the symmetric coverage property.")


if __name__ == "__main__":
    run()
