"""
Input generators for carry-wave experiments.

Each generator yields (a, b) pairs suitable for feeding into the simulator.
The ensembles are chosen to produce geometrically distinctive carry patterns
rather than statistical uniformity.

Design note: generators are plain Python generators so they can be consumed
lazily for large-scale experiments.
"""

from __future__ import annotations

from typing import Generator, Tuple
import random

import numpy as np


def _reverse_bits(n: int, width: int) -> int:
    """Reverse the bits of n within the given width."""
    result = 0
    for i in range(width):
        if (n >> i) & 1:
            result |= 1 << (width - 1 - i)
    return result


def random_pairs(
    bit_width: int = 32, count: int = 1000, seed: int | None = None
) -> Generator[Tuple[int, int], None, None]:
    """Uniform random pairs — the null model.

    Both operands are drawn uniformly from [0, 2^bit_width - 1].
    """
    rng = random.Random(seed)
    upper = (1 << bit_width) - 1
    for _ in range(count):
        yield rng.randint(0, upper), rng.randint(0, upper)


def n_plus_one(
    bit_width: int = 32, count: int = 1000, seed: int | None = None
) -> Generator[Tuple[int, int], None, None]:
    """n + 1: pure carry chains.

    Carry length equals the number of trailing ones in n.
    """
    rng = random.Random(seed)
    upper = (1 << bit_width) - 1
    for _ in range(count):
        n = rng.randint(0, upper)
        yield n, 1


def n_plus_n(
    bit_width: int = 32, count: int = 1000, seed: int | None = None
) -> Generator[Tuple[int, int], None, None]:
    """n + n: equivalent to left shift, but carry at every set bit.

    Probes the bit-density of the operand.
    """
    rng = random.Random(seed)
    upper = (1 << (bit_width - 1)) - 1  # Leave room for the shift.
    for _ in range(count):
        n = rng.randint(0, upper)
        yield n, n


def n_plus_shifted(
    bit_width: int = 32, count: int = 1000, seed: int | None = None
) -> Generator[Tuple[int, int], None, None]:
    """n + (n >> 1): self-interference with a one-bit offset.

    Creates overlapping carry patterns between a number and its shifted copy.
    """
    rng = random.Random(seed)
    upper = (1 << bit_width) - 1
    for _ in range(count):
        n = rng.randint(0, upper)
        yield n, n >> 1


def n_plus_reversed(
    bit_width: int = 32, count: int = 1000, seed: int | None = None
) -> Generator[Tuple[int, int], None, None]:
    """n + reverse_bits(n): palindromic interaction.

    Expected to produce symmetric or anti-symmetric carry geometry.
    """
    rng = random.Random(seed)
    upper = (1 << bit_width) - 1
    for _ in range(count):
        n = rng.randint(0, upper)
        yield n, _reverse_bits(n, bit_width)


def near_powers_of_two(
    bit_width: int = 32, count: int = 1000, seed: int | None = None
) -> Generator[Tuple[int, int], None, None]:
    """Numbers just below powers of two: (2^k - 1) + small.

    These are all-ones bit patterns that produce maximal carry chains
    when even a small value is added.
    """
    rng = random.Random(seed)
    for _ in range(count):
        k = rng.randint(2, bit_width - 1)
        n = (1 << k) - 1  # 2^k - 1: k ones in a row.
        addend = rng.randint(1, min(15, (1 << (bit_width - k)) - 1))
        yield n, addend
