# Carry-Active Spans in Binary Addition Under Structured Operand Transforms

## Abstract

Binary addition, when modelled as a local propagation process on a one-dimensional lattice, reveals geometric structure in its carry dynamics. We study the generate/propagate/kill (G/P/K) field induced by an operand pair and introduce the *global active span from G*: the longest forward span of consecutive non-kill sites beginning at a generate site. This observable measures the maximum region through which carry information can propagate without termination.

We show empirically that structured operand transforms, including right-shift, rotation, and Gray code transforms, approximately preserve first-order G/P/K marginal probabilities while altering the spatial organisation of active sites. This produces longer active spans and heavier-tailed extreme-value distributions than independent random operands. A position-shuffled control preserving exact G/P/K counts collapses the effect to the random baseline, confirming that the phenomenon is driven by spatial organisation rather than marginal composition.

For the right-shift transform \(n+(n\gg 1)\), a simple Markov model predicts an exponential tail rate governed by the spectral radius \(\varphi/2\), where \(\varphi\) is the golden ratio. At 64 bits, the empirical fitted slope \(-0.213\) closely matches the predicted value \(\log(\varphi/2)\approx -0.2119\). The effect is robust across bit widths 16–2048 in the tested samples.

We also identify a distinct reverse-bit regime: bit reversal produces a lower mean active span than the right-shift transform but a heavier extreme tail. Popcount-controlled experiments show that this anomaly is only partly explained by high-popcount outliers; a residual structural effect persists after conditioning on exact popcount, reflecting the global symmetry imposed by bit reversal.

---

## 1. Introduction

Binary addition is usually treated as an arithmetic operation mapping two integers to their sum. However, addition can also be viewed as a local propagation process. At each bit position \(i\), the operand bits \(a_i\) and \(b_i\) determine how carry information behaves locally:

- **Generate** \(G\): \(a_i=1, b_i=1\). A carry is produced unconditionally.
- **Propagate** \(P\): \(a_i\ne b_i\). An incoming carry passes through.
- **Kill** \(K\): \(a_i=0, b_i=0\). Any incoming carry is absorbed.

The outgoing carry obeys the recurrence

\[
c_{i+1}=g_i \lor (p_i \land c_i),
\]

where \(g_i\) and \(p_i\) indicate generate and propagate sites respectively.

This recurrence defines a local dynamical rule on a one-dimensional lattice. The addition process therefore induces a spatial field of local behaviours: some sites generate carry information, some transmit it, and some terminate it.

For independent random operand bits,

\[
P(G)=\frac14,\qquad P(P)=\frac12,\qquad P(K)=\frac14.
\]

In that baseline case, kill sites occur independently with probability \(1/4\), so non-kill runs are governed by a geometric stopping process. Long carry-active regions are therefore exponentially rare.

This paper asks what changes when the operands are not independent, but are related by deterministic bit transforms such as right-shift, rotation, Gray coding, or bit reversal.

The work is not a claim about practical hardware timing. Modern processors commonly use carry-lookahead or parallel-prefix adder designs rather than simple ripple-carry propagation. The present paper studies the mathematical propagation structure induced by the carry recurrence and the geometry of the G/P/K field.

---

## 2. G/P/K Fields and Active Spans

Given two \(w\)-bit operands \(a\) and \(b\), define the G/P/K field

\[
s_0,s_1,\ldots,s_{w-1}
\]

by

\[
s_i =
\begin{cases}
G, & a_i=1,\ b_i=1,\\
P, & a_i\ne b_i,\\
K, & a_i=0,\ b_i=0.
\end{cases}
\]

A carry can survive through \(G\) and \(P\) sites, but is terminated by a \(K\) site. Thus the non-\(K\) sites form connected intervals in the one-dimensional lattice. These intervals are the regions through which carry information can propagate without termination.

We use the following canonical observable.

**Definition.** For a G/P/K field \(s\), the *forward active span from a generate site* \(j\) is the number of consecutive non-\(K\) positions beginning at \(j\), where \(s_j=G\). That is, it counts \(j,j+1,\ldots,m\), where \(s_j,\ldots,s_m\ne K\), and either \(m=w-1\) or \(s_{m+1}=K\).

The *global active span from G* is

\[
M(a,b)=\max_{j:s_j=G} \#\{i\ge j : s_j,s_{j+1},\ldots,s_i\ne K\}.
\]

If the field contains no \(G\) sites, we set \(M(a,b)=0\).

This observable measures the longest region over which a carry generated internally can propagate before encountering a kill site. It differs from the longest non-\(K\) component in one respect: a non-\(K\) component containing only \(P\) sites can transmit an incoming carry, but it does not generate one internally. The global active span from G is therefore the propagation-relevant version of non-\(K\) component length.

All reported active-span values in this paper use this canonical metric unless explicitly stated otherwise.

---

## 3. Random Baseline

For independent random operands, each site is \(K\) with probability \(1/4\) and non-\(K\) with probability \(3/4\). Thus the length of a non-\(K\) run has a geometric tail with rate

\[
P(L\ge \ell)\approx \left(\frac34\right)^\ell,
\]

so that

\[
\log P(L\ge \ell)\sim \ell \log(3/4).
\]

For a \(w\)-bit field, the expected maximum run length is approximately

\[
\frac{\log(wP(K))}{-\log(P(\text{non-}K))}
=
\frac{\log(w/4)}{-\log(3/4)}.
\]

At \(w=64\), this gives

\[
\frac{\log(16)}{-\log(3/4)}\approx 9.64.
\]

In simulation over \(100{,}000\) random 64-bit additions, the empirical mean global active span is approximately \(9.79\). The empirical fitted tail slope is \(-0.297\), close to the theoretical value

\[
\log(3/4)\approx -0.2877.
\]

The small difference is expected because the measured observable is a finite-width maximum and the slope is estimated over a finite fitting range.

This agreement provides a useful baseline: deviations from the random case can be interpreted as changes in the spatial organisation of the G/P/K field.

---

## 4. Structured Operand Transforms

We consider operand pairs of the form

\[
(n,f(n)),
\]

where \(n\) is sampled uniformly and \(f\) is a deterministic bit transform.

| Transform | Definition | Structural property |
|---|---|---|
| Right-shift | \(f(n)=n\gg 1\) | One-bit self-overlap |
| Rotation | \(f(n)=\operatorname{rotate}(n,k)\) | Cyclic self-overlap |
| Gray code | \(f(n)=n\oplus(n\gg1)\) | Local XOR-with-shift |
| Bit reversal | \(f(n)=\operatorname{reverse}(n)\) | Global palindromic pairing |
| Random | \(f(n)=\text{independent random}\) | Independent baseline |

The central question is whether these transforms alter the carry-active geometry of the induced G/P/K field.

---

## 5. Shuffled Control

We first state the decisive control experiment.

For operand pairs \((n,n\gg1)\) at 64 bits, we compute the G/P/K field and then randomly permute its positions while preserving the exact number of \(G\), \(P\), and \(K\) sites. We then recompute the global active span from G.

| Condition | Mean global active span |
|---|---:|
| \(n\gg1\), original | 12.01 |
| \(n\gg1\), shuffled, same G/P/K counts | 9.86 |
| Independent random baseline | 9.81 |

The shuffled field is statistically indistinguishable from the independent random baseline. Thus the increased active span in the structured ensemble is not caused by different numbers of \(G\), \(P\), or \(K\) sites. It is caused by their spatial arrangement.

A block-shuffled control gives the same conclusion at a finer scale:

| Condition | Mean global active span |
|---|---:|
| \(n\gg1\), original | 12.01 |
| \(n\gg1\), block-shuffled, block size 4 | 11.47 |
| \(n\gg1\), fully shuffled | 9.86 |
| Independent random baseline | 9.81 |

The block-shuffled condition partially preserves the effect, indicating that the relevant correlations operate at short spatial range.

All values in this section use \(N=30{,}000\) and seed 42. The independent random baseline of 9.81 agrees with the 9.79 reported at \(N=100{,}000\) in Section 3 within sampling variation.

---

## 6. First-Order Statistics Are Approximately Preserved

At 64 bits and \(N=50{,}000\), the first-order G/P/K marginals are close across ensembles:

| Ensemble | \(P(G)\) | \(P(P)\) | \(P(K)\) |
|---|---:|---:|---:|
| Random | 0.2499 | 0.5003 | 0.2498 |
| \(n\gg1\) | 0.2465 | 0.4997 | 0.2538 |
| rotate(1) | 0.2505 | 0.4996 | 0.2499 |
| Gray code | 0.2538 | 0.4925 | 0.2538 |
| Reverse | 0.2503 | 0.5000 | 0.2497 |

The deviations from the random baseline are small. Yet the induced active-span distributions differ substantially. This indicates that first-order marginals alone do not determine carry geometry.

---

## 7. Structured Transforms Produce Longer Active Spans

Using the canonical metric \(M(a,b)\), we obtain the following 64-bit results:

| Ensemble | Mean global active span | Tail slope | Slope 95% CI |
|---|---:|---:|---:|
| Random | 9.78 | -0.297 | [-0.325, -0.264] |
| \(n\gg1\) | 12.00 | -0.213 | [-0.212, -0.190] |
| rotate(1) | 12.01 | -0.213 | — |
| Gray code | 11.62 | -0.215 | — |
| Reverse | 9.60 | -0.172 | — |

Tail slope denotes a linear fit to \(\log P(M\ge L)\) versus \(L\) over \(L\in[5,40]\), restricted to values where the empirical survival exceeds \(10^{-5}\). Confidence intervals are bootstrap (300 resamples). These slopes are descriptive finite-range fits, not proven asymptotic exponents. The predicted values \(\log(3/4)\approx -0.288\) and \(\log(\varphi/2)\approx -0.212\) both fall within the respective confidence intervals.

The right-shift, rotation, and Gray-code transforms produce substantially longer active spans than independent random operands. The reverse-bit transform has a lower mean than the random case but a shallower fitted tail, indicating a distinct rare-event regime discussed in Section 10.

The near equality between \(n\gg1\) and rotate(1) is consistent with the fact that both transforms induce essentially the same adjacent-bit correlation in the bulk. Rotation differs only in its cyclic boundary condition, which has little effect on the leading bulk behaviour at these widths.

---

## 8. Markov Model for the Right-Shift Transform

For the right-shift transform \(b=n\gg1\), the local G/P/K state at position \(i\) depends on adjacent bits of \(n\). Away from the fixed-width boundary,

\[
a_i=x_i,\qquad b_i=x_{i+1},
\]

where \(x_i\) are independent fair bits. Thus the process can be represented as a Markov chain on adjacent bit-pairs

\[
00,\ 01,\ 10,\ 11.
\]

The corresponding G/P/K states are:

\[
00\mapsto K,\qquad 01\mapsto P,\qquad 10\mapsto P,\qquad 11\mapsto G.
\]

Restricting the transition process to the non-\(K\) states \(\{01,10,11\}\) gives the substochastic matrix

\[
Q=
\begin{pmatrix}
0 & 1/2 & 1/2\\
1/2 & 0 & 0\\
0 & 1/2 & 1/2
\end{pmatrix}.
\]

The characteristic polynomial is

\[
-\lambda\left(\lambda^2-\frac12\lambda-\frac14\right),
\]

so the spectral radius is

\[
\rho(Q)=\frac{1+\sqrt5}{4}=\frac{\varphi}{2}\approx 0.8090.
\]

By Perron–Frobenius theory for irreducible nonnegative matrices, the long-run survival probability of a non-\(K\) path in the bulk decays exponentially at rate \(\rho(Q)\). Thus the predicted tail slope is

\[
\log(\varphi/2)\approx -0.2119.
\]

The empirical 64-bit fitted slope for \(n\gg1\) under the canonical metric is

\[
-0.213,
\]

and the empirical random-baseline slope is \(-0.297\). These compare to predicted values of \(-0.2119\) and \(-0.2877\) respectively, with discrepancies of a few percent attributable to finite-width effects and fitting methodology. The random-baseline fitted slope is somewhat steeper than \(\log(3/4)\), likely because the fitted survival curve is a finite-width maximum rather than a single geometric run; the maximum survival curve has stronger curvature over moderate \(L\) than the asymptotic single-run tail. We therefore treat fitted slopes as descriptive checks of the predicted rates, not as exact estimates.

This calculation does not constitute a full finite-width extreme-value theorem for \(M(a,b)\). Boundary effects, initial distributions, finite-width maxima, and the distinction between non-\(K\) runs and G-seeded active spans all affect constants and finite-size behaviour.

On the last point: the G-seeding condition changes the initial distribution of the survival process (the span starts in state \(11\) rather than an arbitrary non-\(K\) state) but not the exponential tail rate, which depends only on the spectral radius of \(Q\). To see this explicitly, the right Perron eigenvector of \(Q\) is

\[
v = \begin{pmatrix} 1 \\ 1/\varphi \\ 1 \end{pmatrix},
\]

since \(Qv = (\varphi/2)\,v\) (verified by direct multiplication). The G-seeded initial state \(11\) corresponds to the third coordinate, which has nonzero projection onto this mode. Therefore the asymptotic decay rate \(\rho(Q)^\ell\) governs the G-seeded tail identically. The G-seeding and word-boundary conditions affect only the prefactor and finite-size corrections.

The comparison with the random baseline is transparent:

\[
\text{random rate}=3/4,\qquad
\text{right-shift rate}=\varphi/2.
\]

Since

\[
\frac{\varphi}{2}\approx0.8090 > 0.75,
\]

right-shifted operands have heavier carry-active tails than independent random operands.

---

## 9. Scaling Across Bit Widths

The effect persists across bit widths. Using the canonical global active span from G:

| Width | \(N\) | Random mean | \(n\gg1\) mean | Ratio |
|---:|---:|---:|---:|---:|
| 16 | 50,000 | 5.15 | 5.82 | 1.13 |
| 32 | 50,000 | 7.44 | 8.87 | 1.19 |
| 64 | 100,000 | 9.79 | 11.99 | 1.22 |
| 128 | 10,000 | 12.20 | 15.17 | 1.24 |
| 256 | 5,000 | 14.54 | 18.59 | 1.28 |
| 512 | 10,000 | 17.01 | 21.65 | 1.27 |
| 1024 | 5,000 | 19.37 | 24.95 | 1.29 |
| 2048 | 2,000 | 21.68 | 28.34 | 1.31 |

The observed ratio increases over the tested range and does not wash out with increasing width. The spectral-radius calculation suggests that the random and right-shift ensembles have different exponential tail scales, which would imply a limiting ratio of characteristic scales near \(0.2877/0.2119 \approx 1.36\). However, the convergence of finite-width mean ratios to this tail-scale ratio is expected to be slow, and the data do not confirm or reject this specific limit. The empirical result is that the effect persists and strengthens over the tested range.

---

## 10. Reverse-Bit Regime

Bit reversal behaves differently from the local transforms.

At 64 bits under the canonical metric, the reverse-bit transform has a lower mean global active span than the random baseline but a heavier extreme tail:

| Ensemble | Mean | \(P(M\ge20)\) | \(P(M\ge30)\) | Tail slope |
|---|---:|---:|---:|---:|
| Random | 9.78 | 0.0246 | 0.00096 | -0.297 |
| \(n\gg1\) | 12.00 | 0.0803 | 0.00802 | -0.213 |
| Reverse | 9.60 | 0.0483 | 0.01003 | -0.172 |

The threshold probabilities \(P(M\ge20)\) and \(P(M\ge30)\) are included as descriptive tail summaries. They should be interpreted together with the canonical metric definition and the reported fitting range.

For \(n+\operatorname{reverse}(n)\), bit \(i\) of the second operand equals bit \(w-1-i\) of \(n\). A kill site occurs at position \(i\) only when

\[
x_i=0
\quad\text{and}\quad
x_{w-1-i}=0.
\]

Thus \(K\) sites correspond to symmetric zero-pairs. A K-free field requires every mirrored pair to be covered by at least one 1-bit.

Inspection of extreme cases confirms this mechanism: the largest reverse-bit active spans occur in high-popcount operands where symmetric zero-pairs are rare or absent. In one run, the top extreme cases had mean popcount approximately 41.9, compared with about 32.4 for typical random 64-bit operands.

However, popcount alone does not fully explain the anomaly. A popcount-controlled experiment generated 64-bit operands with exact popcounts 24, 28, 32, 36, 40, 44, and 48. At each fixed popcount, reverse-bit operands produced shallower tail slopes than popcount-matched random controls.

For example:

| Popcount | Random slope | Reverse slope | \(P_{\text{random}}(M\ge30)\) | \(P_{\text{reverse}}(M\ge30)\) |
|---:|---:|---:|---:|---:|
| 32 | -0.3852 | -0.2383 | 0.00015 | 0.00360 |
| 36 | -0.2764 | -0.1781 | 0.00375 | 0.01670 |
| 40 | -0.1878 | -0.1197 | 0.02780 | 0.06580 |
| 44 | -0.1092 | -0.0806 | 0.13650 | 0.17395 |
| 48 | -0.0581 | -0.0482 | 0.39390 | 0.36535 |

The reverse-bit anomaly appears to be driven by two interacting effects:

1. **Popcount selection:** high-popcount operands reduce the number of zeros and therefore reduce the availability of kill sites.
2. **Symmetric covering:** bit reversal pairs mirrored positions, so kill sites depend on symmetric zero-pairs rather than independent local pairings.

At popcount 48, the reverse-bit slope remains shallower, but \(P(M\ge30)\) is slightly lower than the popcount-matched random control. This illustrates that the fitted slope is a finite-range shape statistic rather than a complete stochastic ordering: the reverse distribution can have a shallower far-tail decay while crossing the random distribution at moderate thresholds.

This creates a global rare-event regime distinct from the local-correlation mechanism seen in \(n\gg1\), rotation, and Gray code transforms.

---

## 11. Prime and Gap Controls

As a check against overinterpreting the method as a detector of intrinsic number-theoretic structure, we compared primes, semiprimes, and random odd integers under the same carry-active observables.

Across 16- and 32-bit samples (\(N=1{,}000\) per class), primes and random odd integers were essentially indistinguishable under all tested transforms (\(n\gg1\), rotation, Gray code, reversal). Effect sizes ranged from \(dpprox -0.05\) to \(dpprox +0.04\), far below the structured-transform effects of \(dpprox 0.5	ext{--}0.8\). The sign of the small prime/random difference changed across widths, consistent with sampling noise.

Prime-gap experiments similarly showed no evidence of a special prime-specific carry geometry once operand size was controlled.

These controls are included to delimit the interpretation; they are not central to the paper's main claim. The carry-active observable is sensitive primarily to relationships between operands, not to intrinsic arithmetic classes such as primality.

---

## 12. Limitations and Future Work

This paper makes no claim of practical relevance to hardware design and asserts no connection to number-theoretic problems such as the Riemann hypothesis. The contribution is an experimental and partially analytic study of carry-active geometry under structured operand transforms.

Several questions remain open.

1. **Finite-width extreme-value theory.**  
   The Markov spectral-radius calculation explains the observed tail rate for \(n+(n\gg1)\), but a full theorem for the finite-width maximum \(M(a,b)\) would need to account for boundary effects, constants, initial distributions, and the G-seeding condition. A natural conjecture is that the ratio of characteristic tail scales is governed by \(-\log(3/4)\,/\,{-\log(\varphi/2)}\approx 1.36\), but this is not tested here as a finite-width mean-ratio law.

2. **General right-shift offsets.**  
   The case \(n+(n\gg k)\) for \(k>1\) should be analytically tractable using higher-order Markov chains. Deriving the dependence of the tail rate on \(k\) would substantially strengthen the theory.

3. **Residual reverse-bit geometries.**  
   Popcount selection and symmetric zero-pair constraints explain the main reverse-bit heavy-tail mechanism, but the residual fixed-popcount structural effect remains empirically characterised rather than fully derived.

4. **Multiplication and higher-dimensional carry fields.**  
   Partial-product accumulation in binary multiplication induces carry dynamics over a richer space-time structure. Whether analogous active-span observables exist in that setting remains open.

---

## Appendix: Reproducibility

All experiments are implemented in Python using NumPy and Matplotlib and are available at:

\[
\text{https://github.com/memestorm/eureca}
\]

Key parameters for headline results:

- Primary bit width: 64
- Scaling widths: 16–2048
- Sample sizes: \(2{,}000\) to \(100{,}000\), depending on width
- Random seed: 42 unless otherwise specified
- Bootstrap confidence intervals: 1000 resamples, 95% level
- Tail-slope fitting range: \(L\in[5,40]\), restricted to \(P>10^{-5}\)

All reported active-span values use the canonical metric \(M(a,b)\): the maximum forward span of consecutive non-\(K\) sites beginning at a \(G\) site, excluding the terminating \(K\). This metric is unit-tested on hand-constructed fields and verified against explicit carry-recurrence evaluation over \(10{,}000\) random 64-bit additions.

A final numerical audit should associate each reported table with its script, random seed, sample size, and output file before public release.