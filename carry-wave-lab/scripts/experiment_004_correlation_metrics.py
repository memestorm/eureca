#!/usr/bin/env python3
"""
Experiment 004: Correlation metrics — deeper statistical characterisation
of carry-wave structure.

Metrics computed:
  1. Chain length survival curve P(length > L)
  2. Event density by timestep
  3. Spatial autocorrelation of carry generation
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
import matplotlib.pyplot as plt
from carrywave import simulate_addition, compute_metrics
from carrywave.simulator import CellState

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BIT_WIDTH = 32
COUNT = 10000
SEED = 42


def measure_chain_lengths(trace):
    """Extract individual chain lengths from a trace.

    A chain starts at a GENERATED event and follows the diagonal
    (bit+1, timestep+1) until it terminates or exits the grid.
    """
    grid = trace.grid
    timesteps, bit_width = grid.shape
    lengths = []

    for i in range(bit_width):
        if grid[0, i] == CellState.GENERATED:
            length = 0
            t, pos = 1, i + 1
            while t < timesteps and pos < bit_width:
                if grid[t, pos] in (CellState.PROPAGATED, CellState.TERMINATED):
                    length += 1
                    if grid[t, pos] == CellState.TERMINATED:
                        break
                    t += 1
                    pos += 1
                else:
                    break
            lengths.append(length)

    return lengths


def measure_density_by_timestep(trace):
    """Compute fraction of occupied cells at each timestep."""
    grid = trace.grid
    occupied = grid > 0
    return occupied.sum(axis=1) / grid.shape[1]


def spatial_autocorrelation(traces, max_lag=16):
    """Compute autocorrelation of carry generation positions.

    For each trace, we have a binary vector: g[i] = 1 if a carry was
    generated at position i.  We compute the average autocorrelation
    across all traces.
    """
    acorrs = []
    for trace in traces:
        # Generation vector from first row.
        gen = (trace.grid[0, :] == CellState.GENERATED).astype(float)
        if gen.sum() == 0:
            continue
        gen_centered = gen - gen.mean()
        norm = np.dot(gen_centered, gen_centered)
        if norm == 0:
            continue
        acorr = np.correlate(gen_centered, gen_centered, mode="full")
        acorr = acorr[len(gen_centered) - 1:]  # Positive lags only.
        acorr = acorr / norm
        acorrs.append(acorr[:max_lag + 1])

    # Average across traces.
    min_len = min(len(a) for a in acorrs)
    acorrs = np.array([a[:min_len] for a in acorrs])
    return acorrs.mean(axis=0)


def run():
    rng = np.random.default_rng(SEED)
    upper = (1 << BIT_WIDTH) - 1
    operands = rng.integers(0, upper, size=COUNT, endpoint=True)

    print(f"Correlation metrics: bit_width={BIT_WIDTH}, count={COUNT}")
    print()

    # Run three ensembles for comparison.
    ensembles = {
        "random": lambda n: int(rng.integers(0, upper, endpoint=True)),
        "n >> 1": lambda n: int(n) >> 1,
        "reverse": lambda n: int(sum(((int(n) >> i) & 1) << (BIT_WIDTH - 1 - i) for i in range(BIT_WIDTH))),
    }

    all_chains = {}
    all_traces = {}
    all_density_curves = {}

    for ens_name, transform in ensembles.items():
        print(f"  Processing: {ens_name}...")
        chains = []
        traces = []
        density_curves = []

        for n in operands:
            n = int(n)
            b = transform(n)
            trace = simulate_addition(n, b, bit_width=BIT_WIDTH)
            traces.append(trace)
            chains.extend(measure_chain_lengths(trace))
            dc = measure_density_by_timestep(trace)
            density_curves.append(dc)

        all_chains[ens_name] = chains
        all_traces[ens_name] = traces
        # Pad density curves to same length and average.
        max_t = max(len(dc) for dc in density_curves)
        padded = np.zeros((len(density_curves), max_t))
        for i, dc in enumerate(density_curves):
            padded[i, :len(dc)] = dc
        all_density_curves[ens_name] = padded.mean(axis=0)

    # --- Plot 1: Survival curves ---
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    ax = axes[0]
    for ens_name, chains in all_chains.items():
        chains_arr = np.array(chains)
        max_len = chains_arr.max() if len(chains_arr) > 0 else 1
        lengths = np.arange(0, max_len + 1)
        survival = np.array([np.mean(chains_arr > L) for L in lengths])
        ax.semilogy(lengths, survival, linewidth=2, label=ens_name)
    ax.set_xlabel("Chain length L")
    ax.set_ylabel("P(length > L)")
    ax.set_title("Chain length survival curve")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # --- Plot 2: Event density by timestep ---
    ax = axes[1]
    for ens_name, curve in all_density_curves.items():
        # Only plot first 20 timesteps for clarity.
        t_max = min(20, len(curve))
        ax.plot(range(t_max), curve[:t_max], linewidth=2, label=ens_name)
    ax.set_xlabel("Timestep")
    ax.set_ylabel("Mean event density")
    ax.set_title("Carry activity over time")
    ax.legend()
    ax.grid(True, alpha=0.3)

    # --- Plot 3: Spatial autocorrelation ---
    ax = axes[2]
    max_lag = 16
    for ens_name, traces in all_traces.items():
        acorr = spatial_autocorrelation(traces, max_lag=max_lag)
        ax.plot(range(len(acorr)), acorr, "o-", linewidth=2, markersize=4, label=ens_name)
    ax.set_xlabel("Spatial lag (bit positions)")
    ax.set_ylabel("Autocorrelation")
    ax.set_title("Carry generation spatial autocorrelation")
    ax.axhline(0, color="gray", linestyle="--", alpha=0.5)
    ax.legend()
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp004_correlation_metrics.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Print summary.
    print()
    for ens_name, chains in all_chains.items():
        arr = np.array(chains)
        print(f"  {ens_name}: {len(arr)} chains, mean={arr.mean():.2f}, "
              f"median={np.median(arr):.0f}, max={arr.max()}, P(>5)={np.mean(arr>5):.3f}")

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp004_correlation_metrics.png'}")


if __name__ == "__main__":
    run()
