# Carry-Active Components as a Geometric Observable

## Definition

A **carry-active component** is a maximal contiguous subsequence of the
G/P/K field containing no K (kill) sites.

Equivalently: it is a connected component of the non-K subgraph of the
one-dimensional lattice indexed by bit positions.

## Motivation

The carry recurrence c_{i+1} = g_i ∨ (p_i ∧ c_i) has the property that:
- A carry is sustained through any G site (unconditionally regenerated)
- A carry is sustained through any P site (conditionally propagated)
- A carry is terminated only at K sites

Therefore, a carry that enters a carry-active component at a G site will
propagate through all subsequent positions within that component until it
exits at the boundary (the next K site). The component span is an upper
bound on carry propagation distance from any single G site within it.

## Why this is the right observable

1. **It is computable from the static field.** No simulation is needed —
   the component structure is determined entirely by the operand pair's
   bit patterns.

2. **It correlates strongly with dynamic propagation.** Empirically,
   corr(max_component, dynamic_max) ≈ 0.91–0.96 across all ensembles.

3. **It is invariant to propagation order.** Unlike the ripple-carry
   simulation (which proceeds LSB to MSB), the component observable does
   not depend on which carries "arrive first."

4. **It connects to classical models.** For i.i.d. random bits, component
   lengths follow a geometric distribution with parameter P(K) = 1/4, and
   the expected maximum component over w positions follows the
   Erdős–Rényi longest-run asymptotics.

## Connection to percolation theory

Carry-active components are analogous to clusters in 1D site percolation
with occupation probability p = P(non-K) = 3/4. The maximum component
length corresponds to the largest cluster. The structured-transform results
show that spatial correlations in the occupation field can increase the
largest cluster size without changing the occupation probability — a
familiar phenomenon in correlated percolation.
