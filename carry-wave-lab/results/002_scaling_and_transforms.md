> **Historical research log.** Some metric definitions and values in this file were superseded by the canonical metric audit in `output/metric_audit_report.md` and the final paper in `paper/paper.md`.

# Result 002: The n+(n>>1) Effect Scales — And It's Not Alone

**Date:** 2026-06-12  
**Experiments:** 002 (offset sweep), 003 (bit transforms), 004 (correlations), 005 (scaling)

## Headline result

The carry-chain amplification from structured operand relationships is **not
noise**. It persists across bit widths and sample sizes, and the effect
**grows** with scale:

| Width | N | Random mean | n>>1 mean | Absolute gap | Ratio |
|-------|------|-------------|-----------|--------------|-------|
| 16 | 50,000 | 4.926 | 5.649 | +0.724 | 1.147 |
| 32 | 50,000 | 7.328 | 8.751 | +1.422 | 1.194 |
| 64 | 10,000 | 9.771 | 11.997 | +2.226 | 1.228 |
| 128 | 10,000 | 12.171 | 15.139 | +2.969 | 1.244 |

The ratio increases from 1.15 at 16 bits to 1.24 at 128 bits. The effect
does not merely persist — it amplifies. This is not a trivial edge effect.

## Experiment 002: Offset sweep

**n + (n >> k) for k = 1..16, bit_width=32, n=5,000**

| k | Mean max prop | vs random (7.24) |
|---|--------------|-----------------|
| 1 | 8.70 | +1.46 |
| 2 | 8.64 | +1.40 |
| 3 | 8.49 | +1.25 |
| 4 | 8.19 | +0.95 |
| 8 | 6.44 | -0.80 |
| 16 | 5.38 | -1.86 |

Key finding: **k=1 is optimal** (or near-optimal). The effect decays
monotonically as the shift offset increases. By k≈6 we cross below random
baseline. This makes physical sense: larger offsets reduce the bit-overlap
between n and n>>k, eventually making the pair effectively independent.

The crossover point (where n+(n>>k) equals random) is around k=7 for 32-bit
operands. Prediction: the crossover k should scale roughly as log₂(bit_width).

## Experiment 003: Bit transforms

**bit_width=32, n=5,000**

| Transform | Mean max prop | vs random (7.24) |
|-----------|--------------|-----------------|
| random (baseline) | 7.24 | — |
| reverse_bits | 7.54 | +0.30 |
| **gray_code** | **8.34** | **+1.10** |
| rotate(k=1) | 8.69 | +1.45 |
| rotate(k=2) | 8.68 | +1.44 |
| rotate(k=4) | 8.36 | +1.12 |
| rotate(k=8) | 7.07 | -0.17 |

Key findings:

1. **Gray code produces significant carry amplification** (+1.10 above random).
   Gray code differs from n by exactly one bit at each step — this minimal
   perturbation creates maximal carry correlation. This is a novel observation.

2. **Rotation behaves like shift** for small offsets. rotate(1) ≈ shift(1) in
   effect, both producing ~8.7 mean propagation. They diverge at larger offsets
   because rotation wraps high bits to low positions.

3. **Bit reversal is surprisingly weak** (+0.30). Despite being a structured
   transform, the global nature of the permutation destroys most local
   correlation.

## Experiment 004: Correlation metrics

**bit_width=32, n=10,000**

### Chain length statistics

| Ensemble | Chains | Mean length | Median | Max | P(length > 5) |
|----------|--------|-------------|--------|-----|---------------|
| random | 79,803 | 3.51 | 3 | 30 | 0.194 |
| n >> 1 | 77,315 | 5.14 | 4 | 31 | 0.339 |
| reverse | 79,620 | 3.98 | 3 | 31 | 0.221 |

The n>>1 ensemble produces **46% more chains longer than 5** compared to
random. The effect is concentrated in the tail of the distribution.

### Survival curve shape

The chain length survival curve for n>>1 decays more slowly than random,
suggesting a heavier tail. This is consistent with the amplification
mechanism: correlated bit patterns create extended regions favourable to
propagation.

### Spatial autocorrelation

The carry generation positions in n>>1 show positive autocorrelation at
lag 1, decaying to near-zero by lag 3. Random pairs show no significant
autocorrelation at any lag. This confirms that the shifted overlap creates
spatially correlated carry sources.

## Interpretation

The underlying mechanism is now clear:

1. When b = n >> 1, the bit patterns of a and b overlap with a one-position
   offset. This means that wherever a has consecutive 1s, the addition
   will find both generate (g=1) and propagate (p=1) signals in adjacent
   positions.

2. A propagate signal at position i means an arriving carry will pass
   through. Consecutive propagate signals create a "highway" for carry
   propagation.

3. The one-bit offset between n and n>>1 maximises the probability of
   creating these highways: if n has a run of k ones starting at position
   i, then n>>1 has that same run starting at position i+1, and their
   XOR creates a propagate signal over the overlap region.

4. As bit width increases, typical run lengths of random integers grow
   (logarithmically), so the highways get longer — explaining the
   amplifying ratio.

## Open questions

1. **Can we predict the ratio analytically?** The ratio growth from 1.15 to
   1.24 over 16→128 bits looks logarithmic. Is there a closed-form expression?

2. **Gray code mechanism**: The earlier claim "Gray code differs from n by
   exactly one bit" was imprecise. It is *consecutive* Gray codes g(n) and
   g(n+1) that differ by one bit. The transform gray(n) = n XOR (n >> 1)
   introduces a local XOR-with-shift structure, creating operand correlations
   similar to n+(n>>1) but mediated through parity transitions rather than
   direct shifted overlap. The strong amplification (+1.10) likely arises
   because gray(n) shares the shift-correlation mechanism.

3. **Does the tail follow a power law?** The survival curves suggest heavier
   tails for correlated ensembles. A proper fit (exponential vs power-law
   vs geometric) would be informative.

4. **Crossover offset**: The prediction that crossover k ~ log₂(bit_width)
   should be tested at 64 and 128 bits.

## Files

- `output/exp002_offset_sweep.png` — propagation vs shift offset
- `output/exp003_bit_transforms.png` — transform comparison bar chart
- `output/exp004_correlation_metrics.png` — survival, density, autocorrelation
- `output/exp005_scaling.png` — gap and ratio vs bit width
