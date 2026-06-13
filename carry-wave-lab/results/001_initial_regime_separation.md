> **Historical research log.** Some metric definitions and values in this file were superseded by the canonical metric audit in `output/metric_audit_report.md` and the final paper in `paper/paper.md`.

# Result 001: Structured Operand Relationships Produce Distinct Carry-Wave Regimes

**Date:** 2026-06-12  
**Bit width:** 16  
**Ensemble size:** 500 per generator  
**Seed:** 42

## Summary

Structured operand relationships produce measurably distinct carry-wave regimes:
vacuum-like single particles, dense short-lived gases, and correlated
self-interference chains.

## Observed regimes

| Ensemble | Mean max prop | Max | Std | Mean density | Character |
|----------|--------------|-----|-----|--------------|-----------|
| random_pairs | 4.73 | 15 | 2.82 | 0.1576 | Baseline noise |
| n + 1 | 0.87 | 7 | 1.19 | 0.0316 | Vacuum: isolated short chains |
| n + n | 3.31 | 10 | 1.52 | 0.2992 | Dense gas: many short-lived events |
| n + (n >> 1) | 5.23 | 15 | 3.10 | 0.1612 | Self-interference: correlated chains |
| n + reverse_bits(n) | 4.96 | 15 | 3.96 | 0.1541 | Palindromic: wide variance |
| near_powers_of_two | 8.11 | 15 | 4.07 | 0.1034 | Long chains: engineered cascades |

## Key observation

**n + (n >> 1) produces longer carry chains than random pairs** (mean 5.23 vs
4.73, a 10.6% increase). This is not a trivial near-power-of-two effect — the
operands are generic random integers paired with their own shifted copies. The
one-bit offset creates structural correlations that amplify carry propagation.

This suggests that the *relationship* between operands (not just their
individual bit-structure) is a first-order determinant of carry-wave geometry.

## Interpretation

Three qualitatively distinct regimes are visible:

1. **Vacuum** (n + 1): Carry chains are rare and short. The space-time diagram
   is nearly empty. Carry length equals the trailing-ones run length of n.

2. **Dense gas** (n + n): Carries are generated at every set bit but terminate
   immediately (no propagation possible since both operands are identical).
   High event density, minimal propagation distance.

3. **Correlated chains** (n + (n >> 1)): The shifted overlap creates extended
   regions where propagation is favoured. Chains are longer than random
   baseline, with higher variance.

## Next experiments

### 1. Offset sweep: n + (n >> k), k = 1..16

- Plot mean and max carry chain length against shift offset k.
- Determine whether k=1 is optimal or whether longer offsets produce even
  stronger correlations.

### 2. Bit transforms

Compare carry-wave statistics for:
- n + reverse_bits(n)
- n + rotate_bits(n, k)
- n + gray_code(n)

These test whether *structured* bit permutations produce systematically
different carry geometry from random pairings.

### 3. Correlation metrics

Define and measure:
- Carry-chain autocorrelation (does a chain at position i predict a chain at
  position i + δ?)
- Event density by timestep (is carry activity front-loaded or uniform?)
- Chain length survival curve P(length > L)

### 4. Scaling validation

Check whether the 5.23 vs 4.73 gap persists across:
- Bit widths: 16, 32, 64, 128
- Sample sizes: 10k, 100k, 1M

**If the gap persists and scales predictably, this is the first paper-shaped
observation:** a quantitative demonstration that operand correlation structure
maps to carry-wave geometry in a measurable, reproducible way.

## Files

- Traces: `output/trace_*.png`
- Histograms: `output/hist_*.png`
- Script: `scripts/run_demo.py`
