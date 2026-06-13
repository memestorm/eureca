> **Historical research log.** Some metric definitions and values in this file were superseded by the canonical metric audit in `output/metric_audit_report.md` and the final paper in `paper/paper.md`.

# Result 003: The Mechanism — Carry-Active Connected Components

**Date:** 2026-06-12  
**Experiments:** 006, 006b, 007  
**Bit width:** 64, sample size: 50,000

## Headline

Structured operand transforms do not significantly change the marginal
generate/propagate/kill probabilities. Instead, they alter the **spatial
organisation** of G and P sites, producing longer carry-active connected
components through reinforcement and merger.

The carry-active component span (not the simple G-P* chain) is the correct
predictor of dynamic carry propagation, with r = 0.91–0.96 correlation.

## The corrected model

The carry recurrence is:

    c_{i+1} = g_i ∨ (p_i ∧ c_i)

where g_i = a_i & b_i, p_i = a_i ⊕ b_i, k_i = ¬a_i & ¬b_i.

A carry remains active through **any** non-Kill site. Both G and P sites
sustain propagation. Only K sites terminate. Therefore the correct "static
reachable distance" is the **carry-active connected component**: the longest
contiguous run of (G|P) sites, terminated by K.

This differs from the naive G-P*-K model, which only counts P sites after
a single G. The naive model has correlation r ≈ 0.38–0.47 with actual
dynamic propagation. The component model has r ≈ 0.91–0.96.

## Key results

### 1. Component statistics explain the ensemble differences

| Ensemble | Mean max component | Mean dynamic max | Correlation |
|----------|-------------------|-----------------|-------------|
| random | 11.20 | 9.72 | 0.911 |
| n >> 1 | 13.84 | 11.94 | 0.957 |
| rotate(1) | 13.85 | 11.94 | 0.956 |
| gray(n) | 13.84 | 11.56 | 0.951 |
| reverse | 10.53 | 9.56 | 0.964 |

The 23% increase in max component span for n>>1 (13.84 vs 11.20) fully
explains the 23% increase in dynamic max propagation (11.94 vs 9.72).

### 2. Marginal GPK probabilities are nearly unchanged

All ensembles show P(G) ≈ 0.25, P(P) ≈ 0.50, P(K) ≈ 0.25.
The differences are <1%. The effect is invisible to first-order statistics.

### 3. The mechanism is G-density within components

For components with span ≥ 5:

| Ensemble | G/span ratio | Mean G per component | Mean P per component |
|----------|-------------|---------------------|---------------------|
| random | 0.333 | 2.6 | 5.2 |
| n >> 1 | 0.379 | 3.4 | 5.5 |
| rotate(1) | 0.381 | 3.4 | 5.5 |
| gray(n) | 0.313 | 2.8 | 6.1 |
| reverse | 0.334 | 2.7 | 5.4 |

n >> 1 and rotate(1) increase G-density within components (0.38 vs 0.33).
This means G sites are more likely to appear *adjacent to other active sites*
rather than isolated between K sites.

Gray code takes a different path: it reduces G-density but increases P-density
within components (6.1 P per component vs 5.2 for random). Both mechanisms
produce longer components.

### 4. Tail behaviour is exponential with different decay rates

Fitting log P(dynamic max ≥ L) ~ slope × L:

| Ensemble | Slope | Interpretation |
|----------|-------|----------------|
| random | -0.285 | Steepest decay (lightest tail) |
| n >> 1 | -0.202 | 29% shallower |
| rotate(1) | -0.202 | 29% shallower |
| gray(n) | -0.204 | 28% shallower |
| reverse | -0.190 | 33% shallower (strongest tail) |

All tails are approximately exponential (log-linear survival curves).
The structured transforms produce shallower slopes — heavier tails —
meaning extreme-length carry chains are significantly more probable.

### 5. Dynamic max is slightly below static max component

Mean(dynamic - component) ≈ -1.5 to -2.3. This is because not all
components contain a G site at their start — a carry must be *initiated*
by a G site to begin propagation. Components starting with P cannot
self-start. This explains why dynamic < static: the carry can only
reach as far as the component boundary, minus any initial P prefix.

## Revised paper-shaped claim

> Correlated operand transforms leave first-order generate/propagate/kill
> statistics nearly unchanged, yet alter the spatial organisation of active
> sites within carry-active connected components. This produces longer
> components through G-site clustering (n>>1, rotation) or P-run extension
> (Gray code), yielding heavier-tailed extreme-value distributions of carry
> propagation distance.

## Why this matters

The effect is **hidden from marginal analysis**. You cannot detect it by
measuring P(G), P(P), P(K), or even P(P|P). It requires measuring the
**joint spatial structure** — specifically, the length distribution of
maximal (G|P)* runs in the GPK field.

This is analogous to percolation: two lattices can have the same site
occupation probability but different cluster size distributions depending
on spatial correlations.

## Open questions

1. **Analytical model**: Can the component length distribution be derived
   for n+(n>>1)? The bit-overlap structure of n and n>>1 should give a
   tractable Markov model on (G,P,K) transitions conditioned on the
   two-bit-window state.

2. **Reverse anomaly**: reverse_bits shows the shallowest tail slope
   (-0.190) despite having shorter mean components (10.5 vs 13.8).
   This suggests a different tail mechanism — possibly rare long-range
   palindromic alignments creating exceptional components.

3. **Scaling law**: The ratio (n>>1 max / random max) grows from 1.15
   at 16 bits to 1.24 at 128 bits. Does this correspond to the growth
   of max-component expected values under different correlation structures?

## Files

- `output/exp007_static_vs_dynamic.png` — component vs dynamic comparison
- `output/exp006_gpk_transitions.png` — marginal GPK analysis
- `output/exp006b_chain_structure.png` — chain structure deep dive
- `scripts/experiment_007_static_vs_dynamic.py` — full analysis code
