"""
Statistical analysis utilities for carry-wave experiments.

Provides bootstrap confidence intervals, effect sizes, survival curves,
and Kolmogorov-Smirnov comparisons.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np


@dataclass
class EnsembleStats:
    """Summary statistics for a carry-wave ensemble.

    All fields are populated from an array of per-sample metrics.
    """

    name: str
    n_samples: int
    mean: float
    median: float
    std: float
    ci_low: float
    ci_high: float
    tail_5: float   # P(max >= 5)
    tail_10: float  # P(max >= 10)
    tail_15: float  # P(max >= 15)
    tail_20: float  # P(max >= 20)


def compute_ensemble_stats(
    values: np.ndarray,
    name: str = "",
    n_boot: int = 1000,
    ci_level: float = 0.95,
    seed: int = 42,
) -> EnsembleStats:
    """Compute summary statistics with bootstrap CI."""
    rng = np.random.default_rng(seed)
    n = len(values)

    # Bootstrap CI for mean.
    boot_means = np.zeros(n_boot)
    for i in range(n_boot):
        sample = rng.choice(values, size=n, replace=True)
        boot_means[i] = sample.mean()
    alpha = (1 - ci_level) / 2
    ci_low = float(np.quantile(boot_means, alpha))
    ci_high = float(np.quantile(boot_means, 1 - alpha))

    return EnsembleStats(
        name=name,
        n_samples=n,
        mean=float(values.mean()),
        median=float(np.median(values)),
        std=float(values.std()),
        ci_low=ci_low,
        ci_high=ci_high,
        tail_5=float(np.mean(values >= 5)),
        tail_10=float(np.mean(values >= 10)),
        tail_15=float(np.mean(values >= 15)),
        tail_20=float(np.mean(values >= 20)),
    )


def cohen_d(group1: np.ndarray, group2: np.ndarray) -> float:
    """Compute Cohen's d effect size between two groups."""
    n1, n2 = len(group1), len(group2)
    var1, var2 = group1.var(ddof=1), group2.var(ddof=1)
    # Pooled standard deviation.
    pooled_std = np.sqrt(((n1 - 1) * var1 + (n2 - 1) * var2) / (n1 + n2 - 2))
    if pooled_std == 0:
        return 0.0
    return float((group1.mean() - group2.mean()) / pooled_std)


def ks_statistic(group1: np.ndarray, group2: np.ndarray) -> float:
    """Compute two-sample Kolmogorov-Smirnov statistic."""
    all_vals = np.sort(np.unique(np.concatenate([group1, group2])))
    cdf1 = np.searchsorted(np.sort(group1), all_vals, side='right') / len(group1)
    cdf2 = np.searchsorted(np.sort(group2), all_vals, side='right') / len(group2)
    return float(np.max(np.abs(cdf1 - cdf2)))


def survival_curve(values: np.ndarray, max_L: int = 50) -> tuple:
    """Compute survival curve P(value >= L) for L in [0, max_L]."""
    Ls = np.arange(0, max_L + 1)
    survival = np.array([np.mean(values >= L) for L in Ls])
    return Ls, survival


def tail_slope(values: np.ndarray, L_min: int = 5, L_max: int = 40) -> float:
    """Fit exponential tail: log P(max >= L) ~ slope * L."""
    Ls = np.arange(L_min, L_max + 1)
    survival = np.array([np.mean(values >= L) for L in Ls])
    mask = survival > 1e-5
    if mask.sum() < 3:
        return 0.0
    slope, _ = np.polyfit(Ls[mask].astype(float), np.log(survival[mask] + 1e-10), 1)
    return float(slope)


def component_stats_from_field(field: np.ndarray) -> dict:
    """Compute component statistics from a GPK field array.

    field: 1D array where 0=K, 1=G, 2=P.

    Returns dict with:
      - max_component: longest (G|P)* run
      - mean_component: mean length of all components
      - num_components: count of components
      - g_density_in_components: fraction of G sites within components
      - max_p_run: longest consecutive P run within any component
    """
    components = []
    current_len = 0
    current_g = 0
    current_max_p_run = 0
    current_p_run = 0

    for v in field:
        if v > 0:  # G or P
            current_len += 1
            if v == 1:
                current_g += 1
                current_p_run = 0
            else:
                current_p_run += 1
                current_max_p_run = max(current_max_p_run, current_p_run)
        else:
            if current_len > 0:
                components.append((current_len, current_g, current_max_p_run))
            current_len = 0
            current_g = 0
            current_max_p_run = 0
            current_p_run = 0

    if current_len > 0:
        components.append((current_len, current_g, current_max_p_run))

    if not components:
        return {
            "max_component": 0,
            "mean_component": 0.0,
            "num_components": 0,
            "g_density_in_components": 0.0,
            "max_p_run": 0,
        }

    spans = [c[0] for c in components]
    g_counts = [c[1] for c in components]
    total_span = sum(spans)
    total_g = sum(g_counts)

    return {
        "max_component": max(spans),
        "mean_component": float(np.mean(spans)),
        "num_components": len(components),
        "g_density_in_components": total_g / total_span if total_span > 0 else 0.0,
        "max_p_run": max(c[2] for c in components),
    }
