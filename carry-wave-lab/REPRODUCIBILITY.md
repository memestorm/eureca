# Reproducibility

## Canonical Metric Definition

The canonical observable is **max_forward_span** (global active span from G):

> For a G/P/K field of width w, for every position j where s_j = G, count
> consecutive non-K positions starting from j (including j). The metric is
> the maximum of these counts over all G positions.

This is implemented in `src/carrywave/metrics.py`, unit-tested on
hand-constructed fields, and verified against explicit carry-recurrence
evaluation.

## Regenerating Tables

```bash
python scripts/regenerate_tables.py
```

This regenerates the main paper tables (shuffled control, 64-bit transform
comparison, scaling) using the canonical metric.

## Seed Policy

All experiments use `seed=42` unless otherwise noted in the script or paper.

## Sample Sizes by Width

| Width | N (scaling table) |
|------:|------------------:|
| 16    | 50,000            |
| 32    | 50,000            |
| 64    | 100,000           |
| 128   | 10,000            |
| 256   | 5,000             |
| 512   | 10,000            |
| 1024  | 5,000             |
| 2048  | 2,000             |

The 512/1024/2048 rows were generated in a separate run using the same
canonical metric and seed policy. The regenerate_tables.py script covers
widths up to 256; larger widths were validated independently.

## Historical Logs

Files in `results/` contain research logs from iterative development.
Some entries may reference pre-canonical metric definitions or intermediate
values that were later superseded. The authoritative numbers are in
`paper/paper.md` and `output/metric_audit_report.md`.
