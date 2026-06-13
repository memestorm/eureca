#!/usr/bin/env python3
"""
Experiment 007: Static GPK field vs dynamic carry propagation.

Critical diagnostic: experiments 005 and 006b appear to contradict each other.
  - Exp 005: n+(n>>1) produces 22% longer max carry chains than random at 64 bits.
  - Exp 006b: the STATIC G-P*-K chain lengths are nearly identical.

Resolution hypothesis: the dynamic simulator counts chains that SPAN MULTIPLE
static G-P*-K segments. When a carry arrives at a Generate position, the
generate signal is already present — the carry effectively "jumps" across the
G cell and continues into the next P-run. This creates longer *effective*
dynamic chains than any single static segment.

This experiment:
  1. For each addition, compute the static max G-P*-K chain.
  2. Run the dynamic simulation and get the actual max carry propagation.
  3. Compute "dynamic excess" = dynamic_max - static_max.
  4. If structured transforms increase dynamic excess, the mechanism is
     carry-chain MERGING across generate sites, not just longer P-runs.

Additionally:
  5. Measure "effective chain" — the longest connected carry path in the
     dynamic simulation (may span multiple G sites).
  6. Count the number of G sites that a single carry chain traverses.
"""

import sys
import random as pyrandom
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
import matplotlib.pyplot as plt
from carrywave import simulate_addition, compute_metrics
from carrywave.simulator import CellState

OUTPUT_DIR = Path(__file__).resolve().parent.parent / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

BIT_WIDTH = 64
COUNT = 50_000
SEED = 42


def rotate_bits(n: int, k: int, width: int) -> int:
    k = k % width
    mask = (1 << width) - 1
    return ((n << k) | (n >> (width - k))) & mask


def gray_code(n: int) -> int:
    return n ^ (n >> 1)


def reverse_bits(n: int, width: int) -> int:
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def static_max_chain(a: int, b: int, bit_width: int) -> int:
    """Compute max G-P*-K chain length in the static GPK field.

    A chain starts at a G site and extends through consecutive P sites.
    Returns the length of the longest such chain (P-sites only).
    """
    max_chain = 0
    i = 0
    while i < bit_width:
        ai = (a >> i) & 1
        bi = (b >> i) & 1
        if ai == 1 and bi == 1:  # Generate
            length = 0
            j = i + 1
            while j < bit_width:
                aj = (a >> j) & 1
                bj = (b >> j) & 1
                if aj != bj:  # Propagate
                    length += 1
                    j += 1
                else:
                    break
            max_chain = max(max_chain, length)
            i = j
        else:
            i += 1
    return max_chain


def static_carry_active_components(a: int, b: int, bit_width: int) -> list:
    """Compute carry-active connected components in the static GPK field.

    A carry-active component is a maximal contiguous region of non-Kill
    sites. Since c_{i+1} = g_i | (p_i & c_i), both G and P sites keep
    a carry alive. Only K sites terminate propagation.

    Returns a list of dicts, one per component:
      - start: starting bit position
      - span: total length of the component
      - num_G: number of Generate sites (reinforcements)
      - num_P: number of Propagate sites (transmissions)
      - has_initial_G: whether the component starts with G (can self-start)
    """
    components = []
    i = 0
    while i < bit_width:
        ai = (a >> i) & 1
        bi = (b >> i) & 1
        # Check if this is a non-Kill site.
        is_active = (ai == 1 and bi == 1) or (ai != bi)
        if is_active:
            start = i
            num_G = 0
            num_P = 0
            first_is_G = (ai == 1 and bi == 1)
            j = i
            while j < bit_width:
                aj = (a >> j) & 1
                bj = (b >> j) & 1
                if aj == 1 and bj == 1:
                    num_G += 1
                    j += 1
                elif aj != bj:
                    num_P += 1
                    j += 1
                else:
                    break  # Kill terminates.
            components.append({
                "start": start,
                "span": j - start,
                "num_G": num_G,
                "num_P": num_P,
                "has_initial_G": first_is_G,
            })
            i = j
        else:
            i += 1
    return components


def run():
    print("=" * 70)
    print("Experiment 007: Static vs dynamic carry propagation")
    print(f"  bit_width={BIT_WIDTH}, count={COUNT}, seed={SEED}")
    print("=" * 70)
    print()

    rng = pyrandom.Random(SEED)
    upper = (1 << BIT_WIDTH) - 1
    operands = [rng.randint(0, upper) for _ in range(COUNT)]
    rand_b = [rng.randint(0, upper) for _ in range(COUNT)]

    ensembles = {
        "random": rand_b,
        "n >> 1": [n >> 1 for n in operands],
        "rotate(1)": [rotate_bits(n, 1, BIT_WIDTH) for n in operands],
        "gray(n)": [gray_code(n) for n in operands],
        "reverse": [reverse_bits(n, BIT_WIDTH) for n in operands],
    }

    all_results = {}

    print(f"{'Ensemble':<12} {'MaxComp':>8} {'MeanComp':>9} {'DynMax':>8} "
          f"{'MeanG/comp':>11} {'MeanP/comp':>11} {'%hasG':>7}")
    print("-" * 75)

    for name, b_values in ensembles.items():
        static_max_comp = np.zeros(COUNT, dtype=np.int32)     # Max component span.
        static_max_gp_chain = np.zeros(COUNT, dtype=np.int32) # Max G-P* only chain.
        dynamic_maxes = np.zeros(COUNT, dtype=np.int32)
        all_comp_spans = []
        all_comp_g = []
        all_comp_p = []
        all_comp_has_g = []

        for i, (a, b) in enumerate(zip(operands, b_values)):
            # Static: G-P* chain (old model).
            static_max_gp_chain[i] = static_max_chain(a, b, BIT_WIDTH)

            # Static: carry-active components (new model).
            components = static_carry_active_components(a, b, BIT_WIDTH)
            if components:
                spans = [c["span"] for c in components]
                static_max_comp[i] = max(spans)
                for c in components:
                    all_comp_spans.append(c["span"])
                    all_comp_g.append(c["num_G"])
                    all_comp_p.append(c["num_P"])
                    all_comp_has_g.append(c["has_initial_G"])

            # Dynamic simulation.
            trace = simulate_addition(a, b, bit_width=BIT_WIDTH)
            m = compute_metrics(trace)
            dynamic_maxes[i] = m.max_propagation_distance

        all_comp_spans = np.array(all_comp_spans)
        all_comp_g = np.array(all_comp_g)
        all_comp_p = np.array(all_comp_p)
        all_comp_has_g = np.array(all_comp_has_g)

        all_results[name] = {
            "static_max_comp": static_max_comp,
            "static_max_gp_chain": static_max_gp_chain,
            "dynamic_maxes": dynamic_maxes,
            "all_comp_spans": all_comp_spans,
            "all_comp_g": all_comp_g,
            "all_comp_p": all_comp_p,
            "all_comp_has_g": all_comp_has_g,
        }

        frac_has_g = all_comp_has_g.mean() * 100 if len(all_comp_has_g) > 0 else 0
        print(f"{name:<12} {static_max_comp.mean():>8.3f} {all_comp_spans.mean():>9.3f} "
              f"{dynamic_maxes.mean():>8.3f} "
              f"{all_comp_g.mean():>11.3f} {all_comp_p.mean():>11.3f} "
              f"{frac_has_g:>6.1f}%")

    # --- Key comparison ---
    print()
    print("=" * 70)
    print("INTERPRETATION")
    print("=" * 70)
    print()
    print("Carry-active component = maximal contiguous run of non-Kill (G or P) sites.")
    print("Only K sites terminate a carry. G sites reinforce/merge.")
    print()
    print("Static max component:  longest (G|P)* run terminated by K")
    print("Static max G-P* chain: longest G followed by only P sites (old model)")
    print("Dynamic max:           actual carry propagation from simulation")
    print()
    print("If max_component ≈ dynamic_max >> G-P*_chain:")
    print("  → G-reinforcement is the mechanism. Chains merge through G sites.")
    print()

    for name, r in all_results.items():
        corr_comp = np.corrcoef(r["static_max_comp"], r["dynamic_maxes"])[0, 1]
        corr_gp = np.corrcoef(r["static_max_gp_chain"], r["dynamic_maxes"])[0, 1]
        mean_excess = (r["dynamic_maxes"] - r["static_max_comp"]).mean()
        print(f"  {name:<12}: corr(component,dyn)={corr_comp:.4f}  "
              f"corr(G-P*,dyn)={corr_gp:.4f}  "
              f"mean(dyn-comp)={mean_excess:+.3f}")

    # --- Plots ---
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    colors = {"random": "#457b9d", "n >> 1": "#e63946", "rotate(1)": "#2a9d8f",
              "gray(n)": "#e9c46a", "reverse": "#264653"}

    # Plot 1: Component span survival curves.
    ax = axes[0, 0]
    Ls = np.arange(0, 40)
    for name, r in all_results.items():
        survival = [np.mean(r["static_max_comp"] >= L) for L in Ls]
        ax.semilogy(Ls, np.array(survival) + 1e-10, linewidth=2,
                    color=colors[name], label=f"{name}")
    ax.set_xlabel("Component span L")
    ax.set_ylabel("P(max component ≥ L)")
    ax.set_title("Carry-active component span: survival curves")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-4, 1.1)

    # Plot 2: Component span vs dynamic max (scatter for n>>1).
    ax = axes[0, 1]
    r = all_results["n >> 1"]
    idx = np.random.default_rng(42).choice(COUNT, size=3000, replace=False)
    ax.scatter(r["static_max_comp"][idx], r["dynamic_maxes"][idx],
               alpha=0.2, s=8, color="#e63946", label="n>>1")
    r2 = all_results["random"]
    idx2 = np.random.default_rng(43).choice(COUNT, size=3000, replace=False)
    ax.scatter(r2["static_max_comp"][idx2], r2["dynamic_maxes"][idx2],
               alpha=0.2, s=8, color="#457b9d", label="random")
    ax.plot([0, 50], [0, 50], "k--", linewidth=1, alpha=0.5)
    ax.set_xlabel("Max carry-active component span (static)")
    ax.set_ylabel("Max carry propagation (dynamic)")
    ax.set_title("Static component predicts dynamic propagation")
    ax.legend(fontsize=8)
    ax.set_xlim(0, 45)
    ax.set_ylim(0, 45)
    ax.grid(True, alpha=0.3)

    # Plot 3: G-reinforcements per component.
    ax = axes[1, 0]
    for name, r in all_results.items():
        # Only components with span >= 3 (interesting ones).
        mask = r["all_comp_spans"] >= 3
        if mask.sum() > 0:
            g_per_span = r["all_comp_g"][mask] / r["all_comp_spans"][mask]
            bins = np.linspace(0, 1, 30)
            hist, _ = np.histogram(g_per_span, bins=bins, density=True)
            ax.plot(bins[:-1], hist, linewidth=2, color=colors[name], label=name)
    ax.set_xlabel("G-fraction (num_G / span) in components with span ≥ 3")
    ax.set_ylabel("Density")
    ax.set_title("G-site density within carry-active components")
    ax.axvline(0.25, color="gray", linestyle="--", alpha=0.5, label="P(G)=0.25 expected")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    # Plot 4: Dynamic max survival (final comparison).
    ax = axes[1, 1]
    for name, r in all_results.items():
        survival = [np.mean(r["dynamic_maxes"] >= L) for L in Ls]
        ax.semilogy(Ls, np.array(survival) + 1e-10, linewidth=2,
                    color=colors[name], label=name)
    # Fit line for random.
    r = all_results["random"]
    surv_rand = np.array([np.mean(r["dynamic_maxes"] >= L) for L in Ls])
    mask = surv_rand > 1e-4
    if mask.sum() > 5:
        slope, intercept = np.polyfit(Ls[mask].astype(float), np.log(surv_rand[mask] + 1e-10), 1)
        ax.semilogy(Ls, np.exp(intercept + slope * Ls), "k--", linewidth=1.5,
                    label=f"exp fit (slope={slope:.3f})")
    ax.set_xlabel("Max propagation distance L")
    ax.set_ylabel("P(dynamic max ≥ L)")
    ax.set_title("Dynamic max propagation: survival with exponential fit")
    ax.legend(fontsize=7)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(1e-4, 1.1)

    plt.tight_layout()
    fig.savefig(OUTPUT_DIR / "exp007_static_vs_dynamic.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    print(f"\n  Plot saved: {OUTPUT_DIR / 'exp007_static_vs_dynamic.png'}")

    # --- Tail fit ---
    print()
    print("=" * 70)
    print("TAIL FIT: log P(dynamic max >= L) vs L")
    print("=" * 70)
    print()
    print("If log-linear → exponential tail. Slope gives effective decay rate.")
    print("Shallower slope = heavier tail = longer chains.")
    print()
    Ls_fit = np.arange(5, 30)
    for name, r in all_results.items():
        survival = np.array([np.mean(r["dynamic_maxes"] >= L) for L in Ls_fit])
        mask = survival > 1e-5
        if mask.sum() > 3:
            log_surv = np.log(survival[mask])
            x = Ls_fit[mask].astype(float)
            slope, intercept = np.polyfit(x, log_surv, 1)
            print(f"  {name:<12}: slope={slope:.4f}  (shallower = heavier tail)")

    # --- Component structure summary ---
    print()
    print("=" * 70)
    print("COMPONENT STRUCTURE: Why n>>1 produces longer components")
    print("=" * 70)
    print()
    print("For components with span >= 5:")
    for name, r in all_results.items():
        mask = r["all_comp_spans"] >= 5
        n_comps = mask.sum()
        if n_comps > 0:
            mean_g = r["all_comp_g"][mask].mean()
            mean_p = r["all_comp_p"][mask].mean()
            mean_span = r["all_comp_spans"][mask].mean()
            g_frac = mean_g / mean_span
            print(f"  {name:<12}: {n_comps:>7} components, mean_span={mean_span:.1f}, "
                  f"G/span={g_frac:.3f}, mean_G={mean_g:.1f}, mean_P={mean_p:.1f}")


if __name__ == "__main__":
    run()
