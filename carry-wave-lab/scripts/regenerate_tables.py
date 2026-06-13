#!/usr/bin/env python3
"""
Regenerate all key paper tables using the canonical max_forward_span metric.

Produces:
  1. Shuffled-control table (Section 7)
  2. Main 64-bit transform table (Section 8)
  3. Scaling table (Section 10)
  4. Discrepancy report explaining 8.81 vs 9.74
"""

import sys
import random as pyrandom
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
from carrywave import simulate_addition, compute_metrics
from carrywave.metrics import max_forward_span_from_field

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
SEED = 42


def make_field(a: int, b: int, bw: int) -> np.ndarray:
    field = np.zeros(bw, dtype=np.int8)
    for i in range(bw):
        ai = (a >> i) & 1
        bi = (b >> i) & 1
        if ai == 1 and bi == 1:
            field[i] = 1
        elif ai != bi:
            field[i] = 2
    return field


def reverse_bits(n, width):
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def rotate_bits(n, k, width):
    k = k % width
    mask = (1 << width) - 1
    return ((n << k) | (n >> (width - k))) & mask


def gray_code(n):
    return n ^ (n >> 1)


def bootstrap_ci(data, n_boot=1000, seed=42):
    rng = np.random.default_rng(seed)
    means = np.zeros(n_boot)
    for i in range(n_boot):
        sample = rng.choice(data, size=len(data), replace=True)
        means[i] = sample.mean()
    return float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))


def tail_slope(values, L_min=5, L_max=40):
    Ls = np.arange(L_min, L_max + 1)
    survival = np.array([np.mean(values >= L) for L in Ls])
    mask = survival > 1e-5
    if mask.sum() < 3:
        return 0.0
    slope, _ = np.polyfit(Ls[mask].astype(float), np.log(survival[mask] + 1e-10), 1)
    return float(slope)


# =========================================================================
# TABLE 1: Shuffled control (Section 7)
# =========================================================================
def table_shuffled_control():
    print("=" * 70)
    print("TABLE 1: Shuffled Control (64-bit, N=30,000)")
    print("  Metric: max_forward_span (canonical)")
    print("=" * 70)
    print()

    bw = 64
    N = 30_000
    rng = pyrandom.Random(SEED)
    rng_np = np.random.default_rng(SEED)
    upper = (1 << bw) - 1

    operands = [rng.randint(0, upper) for _ in range(N)]

    # 1. n>>1 original
    original_spans = np.zeros(N, dtype=np.int32)
    for i, n in enumerate(operands):
        trace = simulate_addition(n, n >> 1, bit_width=bw)
        original_spans[i] = compute_metrics(trace).max_forward_span

    # 2. n>>1 shuffled (shuffle the GPK field, then recompute)
    shuffled_spans = np.zeros(N, dtype=np.int32)
    for i, n in enumerate(operands):
        field = make_field(n, n >> 1, bw)
        rng_np.shuffle(field)
        shuffled_spans[i] = max_forward_span_from_field(field)

    # 3. Independent random baseline (fresh random pairs)
    rand_spans = np.zeros(N, dtype=np.int32)
    rand_b = [rng.randint(0, upper) for _ in range(N)]
    for i in range(N):
        trace = simulate_addition(operands[i], rand_b[i], bit_width=bw)
        rand_spans[i] = compute_metrics(trace).max_forward_span

    # 4. Block-shuffled (blocks of 4)
    block_spans = np.zeros(N, dtype=np.int32)
    rng_np2 = np.random.default_rng(SEED + 1)
    for i, n in enumerate(operands):
        field = make_field(n, n >> 1, bw)
        # Block shuffle.
        n_blocks = bw // 4
        blocks = [field[j*4:(j+1)*4].copy() for j in range(n_blocks)]
        rng_np2.shuffle(blocks)
        shuffled_field = np.concatenate(blocks)
        block_spans[i] = max_forward_span_from_field(shuffled_field)

    print(f"  {'Condition':<45} {'Mean':>7} {'95% CI':>16}")
    print("  " + "-" * 70)
    for name, data in [
        ("n>>1, original", original_spans),
        ("n>>1, block-shuffled (size 4)", block_spans),
        ("n>>1, fully shuffled (same counts)", shuffled_spans),
        ("Independent random baseline", rand_spans),
    ]:
        ci = bootstrap_ci(data)
        print(f"  {name:<45} {data.mean():>7.3f} [{ci[0]:.3f}, {ci[1]:.3f}]")

    print()
    return {
        "original": float(original_spans.mean()),
        "shuffled": float(shuffled_spans.mean()),
        "block": float(block_spans.mean()),
        "random": float(rand_spans.mean()),
    }


# =========================================================================
# TABLE 2: Main 64-bit transform table (Section 8)
# =========================================================================
def table_transforms():
    print("=" * 70)
    print("TABLE 2: 64-bit Transform Comparison (N=50,000)")
    print("  Metric: max_forward_span (canonical)")
    print("=" * 70)
    print()

    bw = 64
    N = 50_000
    rng = pyrandom.Random(SEED)
    upper = (1 << bw) - 1

    operands = [rng.randint(0, upper) for _ in range(N)]
    rand_b = [rng.randint(0, upper) for _ in range(N)]

    transforms = {
        "Random": lambda n: rand_b[operands.index(n)] if n in operands else rng.randint(0, upper),
        "n >> 1": lambda n: n >> 1,
        "rotate(1)": lambda n: rotate_bits(n, 1, bw),
        "Gray code": lambda n: gray_code(n),
        "Reverse": lambda n: reverse_bits(n, bw),
    }

    # Pre-compute random for speed.
    print(f"  {'Ensemble':<12} {'Mean span':>10} {'Tail slope':>11} {'95% CI':>18}")
    print("  " + "-" * 55)

    results = {}
    for ens_name, transform_fn in transforms.items():
        spans = np.zeros(N, dtype=np.int32)
        if ens_name == "Random":
            for i in range(N):
                trace = simulate_addition(operands[i], rand_b[i], bit_width=bw)
                spans[i] = compute_metrics(trace).max_forward_span
        else:
            for i in range(N):
                trace = simulate_addition(operands[i], transform_fn(operands[i]), bit_width=bw)
                spans[i] = compute_metrics(trace).max_forward_span

        ci = bootstrap_ci(spans)
        sl = tail_slope(spans)
        print(f"  {ens_name:<12} {spans.mean():>10.3f} {sl:>11.4f} [{ci[0]:.3f}, {ci[1]:.3f}]")
        results[ens_name] = {"mean": float(spans.mean()), "slope": sl}

    print()
    return results


# =========================================================================
# TABLE 3: Scaling (Section 10)
# =========================================================================
def table_scaling():
    print("=" * 70)
    print("TABLE 3: Scaling (n>>1 vs random)")
    print("  Metric: max_forward_span (canonical)")
    print("=" * 70)
    print()

    configs = [
        (16, 50_000),
        (32, 50_000),
        (64, 100_000),
        (128, 10_000),
        (256, 5_000),
    ]

    print(f"  {'Width':>5} {'N':>8} {'Random mean':>12} {'n>>1 mean':>10} "
          f"{'Ratio':>6} {'CI random':>16} {'CI n>>1':>16}")
    print("  " + "-" * 80)

    for bw, N in configs:
        upper = (1 << bw) - 1
        rng = pyrandom.Random(SEED)

        if bw <= 63:
            operands = [rng.randint(0, upper) for _ in range(N)]
            rand_b = [rng.randint(0, upper) for _ in range(N)]
        else:
            operands = [rng.randint(0, upper) for _ in range(N)]
            rand_b = [rng.randint(0, upper) for _ in range(N)]

        rand_spans = np.zeros(N, dtype=np.int32)
        shift_spans = np.zeros(N, dtype=np.int32)

        for i in range(N):
            trace = simulate_addition(operands[i], rand_b[i], bit_width=bw)
            rand_spans[i] = compute_metrics(trace).max_forward_span
            trace = simulate_addition(operands[i], operands[i] >> 1, bit_width=bw)
            shift_spans[i] = compute_metrics(trace).max_forward_span

        ratio = shift_spans.mean() / rand_spans.mean()
        ci_r = bootstrap_ci(rand_spans)
        ci_s = bootstrap_ci(shift_spans)

        print(f"  {bw:>5} {N:>8} {rand_spans.mean():>12.3f} {shift_spans.mean():>10.3f} "
              f"{ratio:>6.4f} [{ci_r[0]:.3f},{ci_r[1]:.3f}] [{ci_s[0]:.3f},{ci_s[1]:.3f}]")

    print()


# =========================================================================
# DISCREPANCY REPORT
# =========================================================================
def discrepancy_report():
    print("=" * 70)
    print("DISCREPANCY REPORT: Why 8.81 vs 9.74?")
    print("=" * 70)
    print()

    bw = 64
    N = 30_000
    rng = pyrandom.Random(SEED)
    rng_np = np.random.default_rng(SEED)
    upper = (1 << bw) - 1

    operands = [rng.randint(0, upper) for _ in range(N)]

    # Method A: max_forward_span on a SHUFFLED n>>1 field.
    # This was the "shuffled control" value.
    shuffled_spans = np.zeros(N, dtype=np.int32)
    for i, n in enumerate(operands):
        field = make_field(n, n >> 1, bw)
        rng_np.shuffle(field)
        shuffled_spans[i] = max_forward_span_from_field(field)

    # Method B: max_forward_span on FRESH random pairs.
    # This is the "independent random baseline".
    rand_b = [rng.randint(0, upper) for _ in range(N)]
    fresh_random_spans = np.zeros(N, dtype=np.int32)
    for i in range(N):
        trace = simulate_addition(operands[i], rand_b[i], bit_width=bw)
        fresh_random_spans[i] = compute_metrics(trace).max_forward_span

    print(f"  Method A (shuffled n>>1 field):   mean = {shuffled_spans.mean():.3f}")
    print(f"  Method B (fresh random pairs):    mean = {fresh_random_spans.mean():.3f}")
    print()

    # Why they differ:
    # The n>>1 field has DIFFERENT G/P/K counts than a random field!
    # n>>1: P(K) ≈ 0.2538 (slightly above 0.25)
    # Random: P(K) ≈ 0.2500
    # When we shuffle the n>>1 field, we preserve ITS counts (slightly more K).
    # A fresh random field has P(K) ≈ 0.25 exactly.
    # More K → shorter components → lower metric.

    # Verify: compute average P(K) in the n>>1 fields.
    total_k = 0
    total_cells = 0
    for n in operands[:5000]:
        field = make_field(n, n >> 1, bw)
        total_k += (field == 0).sum()
        total_cells += len(field)

    pk_shift = total_k / total_cells

    total_k2 = 0
    for i in range(5000):
        field = make_field(operands[i], rand_b[i], bw)
        total_k2 += (field == 0).sum()
    pk_random = total_k2 / (5000 * bw)

    print(f"  P(K) in n>>1 fields:      {pk_shift:.5f}")
    print(f"  P(K) in random fields:    {pk_random:.5f}")
    print()
    print("  EXPLANATION:")
    print("  The shuffled n>>1 field preserves the EXACT G/P/K counts of the")
    print("  original n>>1 field. For n>>1, P(K) ≈ 0.254 (slightly above 1/4).")
    print("  A fresh random pair has P(K) ≈ 0.250 exactly.")
    print()
    print("  With slightly more K sites, the shuffled field produces slightly")
    print("  shorter max_forward_spans than a fresh random field.")
    print()
    print("  The correct comparison for the shuffled control is:")
    print("    shuffled n>>1  vs  n>>1 original  (same field, different arrangement)")
    print("  NOT:")
    print("    shuffled n>>1  vs  fresh random   (different fields)")
    print()
    print("  Previous paper text was imprecise: it reported 'shuffled=8.88' alongside")
    print("  'random baseline=8.81' in Section 7, and 'random=9.72' in Section 8.")
    print("  The discrepancy arose because Section 7 and Section 8 used DIFFERENT")
    print("  random baselines:")
    print("    Section 7 'random baseline' = fresh random computed at N=30,000 (happens to be ~8.8)")
    print("    Section 8 'random' = fresh random computed at N=50,000 (happens to be ~9.7)")
    print()
    print("  WAIT — let me check if this is actually a metric definition difference...")
    print()

    # Check: are the numbers consistent NOW with the canonical metric?
    # At N=30,000 vs N=50,000, random baseline should be the SAME (sampling noise aside).
    rng2 = pyrandom.Random(SEED + 999)
    fresh_30k = np.zeros(30_000, dtype=np.int32)
    for i in range(30_000):
        a = rng2.randint(0, upper)
        b = rng2.randint(0, upper)
        trace = simulate_addition(a, b, bit_width=bw)
        fresh_30k[i] = compute_metrics(trace).max_forward_span

    rng3 = pyrandom.Random(SEED + 888)
    fresh_50k = np.zeros(50_000, dtype=np.int32)
    for i in range(50_000):
        a = rng3.randint(0, upper)
        b = rng3.randint(0, upper)
        trace = simulate_addition(a, b, bit_width=bw)
        fresh_50k[i] = compute_metrics(trace).max_forward_span

    print(f"  Fresh random (seed+999, N=30k): mean = {fresh_30k.mean():.3f}")
    print(f"  Fresh random (seed+888, N=50k): mean = {fresh_50k.mean():.3f}")
    print()
    print("  If these are close (~9.7), the earlier 8.81 was from the OLD metric")
    print("  definition (which counted differently).")
    print()


# =========================================================================
# Main
# =========================================================================
def main():
    t1 = table_shuffled_control()
    t2 = table_transforms()
    discrepancy_report()
    table_scaling()

    print("=" * 70)
    print("SUMMARY: Canonical metric regeneration complete.")
    print("=" * 70)


if __name__ == "__main__":
    main()
