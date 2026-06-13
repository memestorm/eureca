"""
Unit tests for the canonical max_forward_span metric.

Tests use hand-constructed G/P/K strings where the answer is known exactly.
Notation: G=1, P=2, K=0 in arrays.
"""

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

import numpy as np
from carrywave import simulate_addition, compute_metrics
from carrywave.metrics import max_forward_span_from_field, _compute_max_forward_span


def test_empty_field():
    """All K: no G sites, metric = 0."""
    field = np.array([0, 0, 0, 0, 0, 0, 0, 0], dtype=np.int8)
    assert max_forward_span_from_field(field) == 0


def test_single_g():
    """Single G at position 3, surrounded by K. Span = 1 (just the G itself)."""
    field = np.array([0, 0, 0, 1, 0, 0, 0, 0], dtype=np.int8)
    assert max_forward_span_from_field(field) == 1


def test_g_followed_by_p():
    """G P P K. Span from G = 3 (G + 2 P's before K)."""
    field = np.array([0, 1, 2, 2, 0, 0, 0, 0], dtype=np.int8)
    assert max_forward_span_from_field(field) == 3


def test_g_followed_by_p_to_boundary():
    """G P P P (no K, reaches end). Span = 4."""
    field = np.array([1, 2, 2, 2], dtype=np.int8)
    assert max_forward_span_from_field(field) == 4


def test_g_at_end():
    """K K K G. Span = 1 (G at last position, nothing after)."""
    field = np.array([0, 0, 0, 1], dtype=np.int8)
    assert max_forward_span_from_field(field) == 1


def test_multiple_g_sites():
    """Two G sites with different spans. G P K G P P P K. Best = 4."""
    field = np.array([1, 2, 0, 1, 2, 2, 2, 0], dtype=np.int8)
    # First G at 0: span = 2 (G, P, then K at position 2).
    # Second G at 3: span = 4 (G, P, P, P, then K at position 7).
    assert max_forward_span_from_field(field) == 4


def test_g_followed_by_g():
    """G G K. Two G's in a row. First G: span = 2 (G, G before K). Second G: span = 1."""
    field = np.array([1, 1, 0, 0], dtype=np.int8)
    assert max_forward_span_from_field(field) == 2


def test_full_width_no_k():
    """G P G P P G P P (no K anywhere). Span from first G = 8."""
    field = np.array([1, 2, 1, 2, 2, 1, 2, 2], dtype=np.int8)
    assert max_forward_span_from_field(field) == 8


def test_p_only_no_g():
    """P P P P (no G). Metric = 0 because no generate site."""
    field = np.array([2, 2, 2, 2], dtype=np.int8)
    assert max_forward_span_from_field(field) == 0


def test_interleaved():
    """K G P K G P P K G K. Spans: G@1→2, G@4→3, G@8→1. Max=3."""
    field = np.array([0, 1, 2, 0, 1, 2, 2, 0, 1, 0], dtype=np.int8)
    assert max_forward_span_from_field(field) == 3


def test_15_plus_1():
    """15 + 1 in 8 bits.
    a = 00001111, b = 00000001.
    Bit 0: a=1,b=1 → G
    Bit 1: a=1,b=0 → P
    Bit 2: a=1,b=0 → P
    Bit 3: a=1,b=0 → P
    Bit 4-7: a=0,b=0 → K
    Field: G P P P K K K K
    Span from G at 0: 4 positions (G, P, P, P) then K at 4.
    """
    trace = simulate_addition(15, 1, bit_width=8)
    m = compute_metrics(trace)
    assert m.max_forward_span == 4


def test_7_plus_1():
    """7 + 1 in 8 bits.
    a = 00000111, b = 00000001.
    Bit 0: a=1,b=1 → G
    Bit 1: a=1,b=0 → P
    Bit 2: a=1,b=0 → P
    Bit 3-7: a=0,b=0 → K
    Span from G at 0: 3.
    """
    trace = simulate_addition(7, 1, bit_width=8)
    m = compute_metrics(trace)
    assert m.max_forward_span == 3


def test_5_plus_3():
    """5 + 3 in 8 bits.
    a = 00000101, b = 00000011.
    Bit 0: a=1,b=1 → G
    Bit 1: a=0,b=1 → P
    Bit 2: a=1,b=0 → P
    Bit 3-7: a=0,b=0 → K
    Span from G at 0: 3 (G, P, P then K at 3).
    """
    trace = simulate_addition(5, 3, bit_width=8)
    m = compute_metrics(trace)
    assert m.max_forward_span == 3


def test_consistency_field_vs_integer():
    """Verify max_forward_span_from_field matches _compute_max_forward_span."""
    import random
    rng = random.Random(42)
    for _ in range(1000):
        a = rng.randint(0, (1 << 32) - 1)
        b = rng.randint(0, (1 << 32) - 1)
        bw = 32

        # Build field array.
        field = np.zeros(bw, dtype=np.int8)
        for i in range(bw):
            ai = (a >> i) & 1
            bi = (b >> i) & 1
            if ai == 1 and bi == 1:
                field[i] = 1
            elif ai != bi:
                field[i] = 2

        from_field = max_forward_span_from_field(field)
        from_ints = _compute_max_forward_span(a, b, bw)
        assert from_field == from_ints, f"Mismatch: field={from_field}, ints={from_ints} for a={a}, b={b}"


def test_consistency_with_simulator():
    """Verify compute_metrics matches the field-based computation."""
    import random
    rng = random.Random(99)
    for _ in range(500):
        a = rng.randint(0, (1 << 64) - 1)
        b = rng.randint(0, (1 << 64) - 1)
        bw = 64

        trace = simulate_addition(a, b, bit_width=bw)
        m = compute_metrics(trace)

        # Build field and compute directly.
        field = np.zeros(bw, dtype=np.int8)
        for i in range(bw):
            ai = (a >> i) & 1
            bi = (b >> i) & 1
            if ai == 1 and bi == 1:
                field[i] = 1
            elif ai != bi:
                field[i] = 2

        expected = max_forward_span_from_field(field)
        assert m.max_forward_span == expected, (
            f"Mismatch: metrics={m.max_forward_span}, field={expected} for a={a}, b={b}"
        )


if __name__ == "__main__":
    tests = [
        test_empty_field,
        test_single_g,
        test_g_followed_by_p,
        test_g_followed_by_p_to_boundary,
        test_g_at_end,
        test_multiple_g_sites,
        test_g_followed_by_g,
        test_full_width_no_k,
        test_p_only_no_g,
        test_interleaved,
        test_15_plus_1,
        test_7_plus_1,
        test_5_plus_3,
        test_consistency_field_vs_integer,
        test_consistency_with_simulator,
    ]

    passed = 0
    failed = 0
    for test in tests:
        try:
            test()
            print(f"  ✓ {test.__name__}")
            passed += 1
        except AssertionError as e:
            print(f"  ✗ {test.__name__}: {e}")
            failed += 1

    print(f"\n{passed} passed, {failed} failed.")
    if failed > 0:
        sys.exit(1)
