#!/usr/bin/env python3
"""
Experiment 009: Stress test — try to kill the result.

Run the core comparison (n>>1 vs random) at:
  - 512, 1024, 2048 bits
  - N = 100,000 (or as high as feasible within runtime)

Plus: N = 1,000,000 at 64 bits for the flagship width.

If the ratio holds (or continues to grow), the result is robust.
If it collapses, we know the boundary.

Also: verify the 100% agreement claim at extreme widths.
"""

import sys
import random as pyrandom
from pathlib import Path
import time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
from carrywave import simulate_addition, compute_metrics

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42


def run_ensemble_fast(operands, transform_fn, bit_width):
    """Run ensemble, return array of global_active_component_max values."""
    results = np.zeros(len(operands), dtype=np.int32)
    for i, n in enumerate(operands):
        trace = simulate_addition(n, transform_fn(n), bit_width=bit_width)
        m = compute_metrics(trace)
        results[i] = m.global_active_component_max
    return results


def bootstrap_ci(data, n_boot=1000, ci=0.95, seed=42):
    rng = np.random.default_rng(seed)
    means = np.zeros(n_boot)
    for i in range(n_boot):
        sample = rng.choice(data, size=len(data), replace=True)
        means[i] = sample.mean()
    alpha = (1 - ci) / 2
    return np.quantile(means, alpha), np.quantile(means, 1 - alpha)


def verify_agreement(bit_width, count=1000):
    """Verify ripple_max_chain == global_active_component_max."""
    rng = pyrandom.Random(SEED + bit_width)
    upper = (1 << bit_width) - 1
    agree = 0
    for _ in range(count):
        a = rng.randint(0, upper)
        b = rng.randint(0, upper)
        trace = simulate_addition(a, b, bit_width=bit_width)
        m = compute_metrics(trace)
        if m.ripple_max_chain == m.global_active_component_max:
            agree += 1
    return agree, count


def run():
    print("=" * 70)
    print("Experiment 009: Stress test — can we kill the result?")
    print("=" * 70)
    print()

    # --- Part A: Metric agreement at extreme widths ---
    print("PART A: Metric agreement verification")
    print("-" * 50)
    for bw in [256, 512, 1024]:
        agree, total = verify_agreement(bw, count=500)
        print(f"  {bw:>5} bits: {agree}/{total} agree ({agree/total*100:.1f}%)")
    print()

    # --- Part B: Large N at 64 bits ---
    print("PART B: N = 1,000,000 at 64 bits")
    print("-" * 50)
    bw = 64
    count = 1_000_000
    rng = pyrandom.Random(SEED)
    upper = (1 << bw) - 1

    print(f"  Generating {count:,} operands...")
    t0 = time.time()
    operands = [rng.randint(0, upper) for _ in range(count)]
    rand_b = [rng.randint(0, upper) for _ in range(count)]
    print(f"  Generated in {time.time()-t0:.1f}s")

    print(f"  Running random baseline...")
    t0 = time.time()
    rand_maxes = np.zeros(count, dtype=np.int32)
    for i in range(count):
        trace = simulate_addition(operands[i], rand_b[i], bit_width=bw)
        rand_maxes[i] = compute_metrics(trace).global_active_component_max
    t_rand = time.time() - t0
    print(f"  Done in {t_rand:.1f}s")

    print(f"  Running n>>1...")
    t0 = time.time()
    shift_maxes = np.zeros(count, dtype=np.int32)
    for i in range(count):
        trace = simulate_addition(operands[i], operands[i] >> 1, bit_width=bw)
        shift_maxes[i] = compute_metrics(trace).global_active_component_max
    t_shift = time.time() - t0
    print(f"  Done in {t_shift:.1f}s")

    rand_ci = bootstrap_ci(rand_maxes)
    shift_ci = bootstrap_ci(shift_maxes)
    ratio = shift_maxes.mean() / rand_maxes.mean()

    print()
    print(f"  Random:  mean={rand_maxes.mean():.4f}  CI=[{rand_ci[0]:.4f}, {rand_ci[1]:.4f}]")
    print(f"  n>>1:    mean={shift_maxes.mean():.4f}  CI=[{shift_ci[0]:.4f}, {shift_ci[1]:.4f}]")
    print(f"  Ratio:   {ratio:.5f}")
    print(f"  Gap:     {shift_maxes.mean() - rand_maxes.mean():.4f}")
    print(f"  CIs overlap: {rand_ci[1] > shift_ci[0]}")
    print()

    # Tail comparison at 64 bits, N=1M.
    Ls = np.arange(5, 50)
    rand_surv = np.array([np.mean(rand_maxes >= L) for L in Ls])
    shift_surv = np.array([np.mean(shift_maxes >= L) for L in Ls])

    # Fit slopes.
    mask_r = rand_surv > 1e-6
    mask_s = shift_surv > 1e-6
    slope_r, _ = np.polyfit(Ls[mask_r].astype(float), np.log(rand_surv[mask_r]), 1)
    slope_s, _ = np.polyfit(Ls[mask_s].astype(float), np.log(shift_surv[mask_s]), 1)
    print(f"  Tail slope random: {slope_r:.5f}")
    print(f"  Tail slope n>>1:   {slope_s:.5f}")
    print()

    # --- Part C: Extreme bit widths ---
    print("PART C: Extreme bit widths (512, 1024, 2048)")
    print("-" * 50)

    extreme_widths = [512, 1024, 2048]
    # Smaller N for wide widths due to runtime.
    counts = {512: 10_000, 1024: 5_000, 2048: 2_000}

    all_ratios = []
    all_bws = [16, 32, 64, 128, 256, 512, 1024, 2048]

    # Include previously known ratios.
    known_ratios = {16: 1.1398, 32: 1.1941, 64: ratio, 128: 1.2439, 256: 1.2786}

    for bw in extreme_widths:
        count_bw = counts[bw]
        rng_bw = pyrandom.Random(SEED)
        upper_bw = (1 << bw) - 1

        print(f"\n  {bw} bits, N={count_bw:,}:")
        t0 = time.time()
        ops = [rng_bw.randint(0, upper_bw) for _ in range(count_bw)]
        rbs = [rng_bw.randint(0, upper_bw) for _ in range(count_bw)]

        rand_m = np.zeros(count_bw, dtype=np.int32)
        shift_m = np.zeros(count_bw, dtype=np.int32)

        for i in range(count_bw):
            trace = simulate_addition(ops[i], rbs[i], bit_width=bw)
            rand_m[i] = compute_metrics(trace).global_active_component_max
            trace = simulate_addition(ops[i], ops[i] >> 1, bit_width=bw)
            shift_m[i] = compute_metrics(trace).global_active_component_max

        r = shift_m.mean() / rand_m.mean()
        ci_r = bootstrap_ci(rand_m)
        ci_s = bootstrap_ci(shift_m)
        elapsed = time.time() - t0

        known_ratios[bw] = r
        print(f"    Random: mean={rand_m.mean():.3f}  CI=[{ci_r[0]:.3f}, {ci_r[1]:.3f}]")
        print(f"    n>>1:   mean={shift_m.mean():.3f}  CI=[{ci_s[0]:.3f}, {ci_s[1]:.3f}]")
        print(f"    Ratio:  {r:.4f}")
        print(f"    Time:   {elapsed:.1f}s")

    # --- Summary table ---
    print("\n" + "=" * 70)
    print("SUMMARY: Ratio across all bit widths")
    print("=" * 70)
    print(f"{'Width':>6} {'Ratio':>8}")
    print("-" * 16)
    for bw in sorted(known_ratios.keys()):
        print(f"{bw:>6} {known_ratios[bw]:>8.4f}")

    # Check monotonicity.
    ratios_sorted = [known_ratios[bw] for bw in sorted(known_ratios.keys())]
    is_monotone = all(ratios_sorted[i] <= ratios_sorted[i+1] for i in range(len(ratios_sorted)-1))
    print(f"\n  Monotonically increasing: {is_monotone}")

    # Attempt log fit: ratio = a + b * log2(width)
    bws_arr = np.array(sorted(known_ratios.keys()), dtype=float)
    ratios_arr = np.array([known_ratios[int(bw)] for bw in bws_arr])
    log_bws = np.log2(bws_arr)
    slope_fit, intercept_fit = np.polyfit(log_bws, ratios_arr, 1)
    predicted = intercept_fit + slope_fit * log_bws
    residuals = ratios_arr - predicted
    r_squared = 1 - np.sum(residuals**2) / np.sum((ratios_arr - ratios_arr.mean())**2)

    print(f"\n  Log fit: ratio ≈ {intercept_fit:.4f} + {slope_fit:.4f} × log₂(width)")
    print(f"  R² = {r_squared:.4f}")

    # Save the ratio plot.
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(bws_arr, ratios_arr, "o-", color="#e63946", linewidth=2, markersize=8)
    ax.plot(bws_arr, predicted, "--", color="#457b9d", linewidth=1.5, label=f"log₂ fit (R²={r_squared:.3f})")
    ax.set_xscale("log", base=2)
    ax.set_xlabel("Bit width")
    ax.set_ylabel("Ratio: mean(n>>1) / mean(random)")
    ax.set_title("Structured/random carry propagation ratio vs bit width")
    ax.axhline(1.0, color="gray", linestyle="--", alpha=0.3)
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.set_xticks(bws_arr)
    ax.set_xticklabels([str(int(b)) for b in bws_arr], rotation=45)
    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp009_ratio_vs_width.png", dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp009_ratio_vs_width.png'}")

    print("\n" + "=" * 70)
    print("VERDICT")
    print("=" * 70)
    if is_monotone and known_ratios.get(2048, 0) > 1.2:
        print("  The result SURVIVES at extreme scales.")
        print("  The ratio continues to grow monotonically through 2048 bits.")
        print("  This is a robust phenomenon.")
    else:
        print("  The result shows unexpected behaviour at large widths.")
        print("  Further investigation needed.")


if __name__ == "__main__":
    run()
