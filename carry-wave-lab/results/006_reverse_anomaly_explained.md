> **Historical research log.** Some metric definitions and values in this file were superseded by the canonical metric audit in `output/metric_audit_report.md` and the final paper in `paper/paper.md`.

# Result 006: Reverse-Bit Anomaly Explained

**Date:** 2026-06-12  
**Experiment:** 010  
**Parameters:** 64-bit, N = 500,000

## The anomaly

The reverse-bits ensemble has:
- Lower mean propagation than random (9.56 vs 9.74)
- The heaviest tail of all ensembles (slope -0.169 vs -0.292)
- P(≥30) = 0.010, exceeding even n>>1 (0.008)
- Maximum observed propagation: **63** (full width minus one)

## The explanation

### Observation: extreme cases have zero K sites

All top 20 extreme cases have K = 0. Their GPK field is entirely G and P,
meaning the carry-active component spans the entire 64-bit width. The carry
propagates from bit 0 to bit 63 without interruption.

### Why zero K sites can occur

For n + reverse(n), the second operand's bit i equals bit (w-1-i) of n.

Therefore:
- K at position i ⟺ bit_i(n) = 0 AND bit_{w-1-i}(n) = 0

K requires a **symmetric pair** of zero-bits. The 64 positions form 32
symmetric pairs {(i, 63-i)}. A K site appears only when both members of
a pair are zero.

### The covering constraint

For a K-free field (component spanning full width), every symmetric pair
must have at least one 1-bit. This is a **set covering problem**: the
1-bits of n must "cover" all 32 pairs.

A number with popcount p has (64-p) zero-bits distributed across 32 pairs.
K sites appear whenever both members of a pair are zero.

- At popcount 32 (typical): 32 zeros in 32 pairs → many double-zeros → many K sites
- At popcount 42: 22 zeros in 32 pairs → possible to have no double-zeros
- At popcount 48+: 16 zeros in 32 pairs → K-free is likely

### Extreme cases: popcount statistics

| Group | Mean popcount | Mean K sites |
|-------|--------------|-------------|
| Extreme (top 100) | 41.9 | ~0.5 |
| Typical (median prop) | 32.4 | ~14 |

The extreme cases are drawn from the high-popcount tail of the binomial
distribution.

### Why the mean is LOW

Most random 64-bit numbers have popcount ≈ 32 (binomial peak, std ≈ 4).
At popcount 32, symmetric pairs are likely to have both members zero,
creating many K sites and short components. The mean is dominated by these
typical cases. Since reverse(n) introduces no local spatial correlation,
these typical cases actually produce slightly shorter components than
independent random pairs.

### Why the tail is HEAVY

The tail is driven by high-popcount outliers (popcount ≥ 40, occurring in
roughly 3-5% of random numbers). Within this subpopulation, the covering
constraint becomes achievable: few zeros, many pairs, and some arrangements
have no double-zeros at all. When K = 0, the component spans the full width,
producing propagation distances of 50-63.

This is a **rare event** phenomenon. The probability of a full-width
component is small but non-negligible, and when it occurs the propagation
distance jumps to near-maximum.

## Two distinct mechanisms

| Property | n >> 1 | reverse_bits |
|----------|--------|-------------|
| Mechanism | Local spatial correlation | Global covering property |
| Operates at | All popcount levels | High popcount only |
| Effect on mean | Elevated (+22%) | Slightly reduced (-2%) |
| Effect on tail | Heavier (slope -0.22) | Heaviest (slope -0.17) |
| Component structure | Long corridors in mid-field | Full-width or nothing |
| Predictability | Consistent elevation | Bimodal: short or extreme |

## The draftable statement

> The reverse-bit heavy tail arises from a global covering constraint:
> K sites require symmetric zero-pairs, and high-popcount operands can
> satisfy the covering condition across all pairs simultaneously, producing
> full-width carry-active components. This is a distinct mechanism from the
> local spatial correlation that drives the n>>1 effect.

## Verification

The mechanism predicts:
1. Extreme cases should have high popcount → **confirmed** (mean 41.9 vs 32.4)
2. Extreme cases should have K ≈ 0 → **confirmed** (all top 20 have K=0)
3. The effect should intensify if we condition on high popcount → testable
4. The effect should weaken if we condition on popcount = 32 → testable

## Files

- `scripts/experiment_010_reverse_anomaly.py`
- Top-20 bit patterns printed in experiment output
