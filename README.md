# eureca

**Carry-Active Spans in Binary Addition Under Structured Operand Transforms**

This repository contains the code, data, and paper for an exploratory
computational mathematics project studying the geometry of carry propagation
in binary addition.

## Summary

Binary addition can be viewed as a local propagation process over a
generate/propagate/kill (G/P/K) field. We show that structured operand
transforms (right-shift, rotation, Gray code) produce longer carry-active
spans and heavier-tailed propagation distributions than independent random
operands, despite approximately preserving first-order G/P/K marginals.

A shuffled control preserving exact G/P/K counts eliminates the effect,
proving that spatial organisation — not marginal composition — drives the
phenomenon. For the right-shift transform, a Markov model yields spectral
radius φ/2 ≈ 0.809, correctly predicting the observed tail decay rate.

## Repository structure

```
carry-wave-lab/
  paper/
    paper.md                 # Final paper (Markdown with LaTeX math)
    carry_active_spans.tex   # LaTeX version
  src/carrywave/             # Core library
    simulator.py             # Ripple-carry simulator
    metrics.py               # Canonical max_forward_span metric
    generators.py            # Structured ensembles
    visualise.py             # Plotting utilities
    analysis.py              # Statistical tools
  scripts/                   # All experiment scripts
  tests/                     # Unit tests
  results/                   # Research log (chronological)
  output/                    # Generated plots and reports
  notebooks/                 # Interactive exploration
```

## Quick start

```bash
cd carry-wave-lab
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python scripts/run_demo.py
```

## Running tests

```bash
python tests/test_metrics.py
```

## Key results

| Ensemble | Mean active span (64-bit) | Tail slope | Markov prediction |
|----------|--------------------------|-----------|-------------------|
| Random   | 9.78                     | −0.297    | −0.288            |
| n >> 1   | 12.00                    | −0.213    | −0.212            |

The effect persists across bit widths 16–2048.

## Citation

If you use this work, please cite the paper:

> Carry-Active Spans in Binary Addition Under Structured Operand Transforms.
> [arXiv link TBD]

## License

MIT
