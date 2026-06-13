# carry-wave-lab

Core library and experiment scripts for studying carry-active spans in
binary addition under structured operand transforms.

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Usage

```bash
# Quick demo with correctness checks and basic plots
python scripts/run_demo.py

# Run unit tests
python tests/test_metrics.py

# Regenerate the paper's main tables
python scripts/regenerate_tables.py

# Individual experiments (see scripts/ for the full list)
python scripts/experiment_009_stress_test.py
```

## Library

The core library is in `src/carrywave/`:

- `simulator.py` — explicit step-by-step carry propagation
- `metrics.py` — canonical `max_forward_span` metric with unit tests
- `generators.py` — structured input ensembles (n+1, n+n, n>>1, reverse, etc.)
- `visualise.py` — matplotlib space-time diagram plotting
- `analysis.py` — bootstrap CIs, Cohen's d, survival curves, tail slopes

## Metric definition

The canonical observable is `max_forward_span`:

> For a G/P/K field of width w, for every position j where s_j = G, count
> consecutive non-K positions starting from j (including j). The metric is
> the maximum of these counts over all G positions.

This is verified against the carry recurrence and unit-tested on
hand-constructed fields.

## Paper

The paper is in `paper/paper.md` (Markdown) and `paper/carry_active_spans.tex` (LaTeX).
