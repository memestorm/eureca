# Hardware Context Note

## Scope of this work

This paper studies the **mathematical propagation structure** induced by
the carry recurrence c_{i+1} = g_i ∨ (p_i ∧ c_i), not the timing
behaviour of physical adder circuits.

## Relationship to hardware implementations

- **Ripple-carry adders** directly implement the recurrence, propagating
  carry signals from LSB to MSB one position per clock cycle. The
  space-time diagrams in this work correspond exactly to ripple-carry
  execution.

- **Carry-lookahead adders** (CLA) compute carries in parallel using
  group-generate and group-propagate signals over hierarchical blocks.
  They do not eliminate the carry-active component structure — they
  compute it faster.

- **Parallel-prefix adders** (Kogge-Stone, Brent-Kung, etc.) use
  tree-structured networks to resolve all carries in O(log w) time.
  The carry-active component remains the underlying mathematical object;
  the hardware exploits its associative structure for parallelism.

## What we study vs what hardware does

| Aspect | This work | Hardware |
|--------|-----------|----------|
| Object of study | G/P/K field geometry | Critical path delay |
| Key metric | Max component span | Latency (gate delays) |
| Propagation model | Sequential (for analysis) | Parallel (for speed) |
| Concern | Statistical/geometric structure | Timing/power/area |

## No hardware claims

This work makes no claims about:
- Adder performance optimisation
- Critical path reduction
- Circuit design methodology

The carry-active component is used as a **mathematical observable** for
studying the geometry of binary addition, not as a hardware design tool.
