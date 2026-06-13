"""
Carry-wave simulator: explicit step-by-step carry propagation.

Interpretation
--------------
We model binary addition as a 1D cellular automaton on a lattice of bit
positions.  At each timestep a carry signal may be generated, propagated,
or terminated at each cell.  The full evolution is recorded as a space-time
trace suitable for geometric and statistical analysis.

The simulator deliberately avoids Python integer addition for the carry
logic — all propagation is local and explicit.

Design note: the inner loop is pure Python/numpy over a fixed-width bit
array.  This makes it straightforward to later port to CUDA (one thread
per bit position, synchronous timesteps).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import IntEnum
from typing import List

import numpy as np


class CellState(IntEnum):
    """State of a single cell in the space-time diagram."""

    EMPTY = 0        # No carry activity
    GENERATED = 1    # Carry created here this timestep
    PROPAGATED = 2   # Carry passed through from previous position
    TERMINATED = 3   # Carry was absorbed (no further propagation)
    CARRY = 4        # Carry present (generic, used during simulation)


@dataclass
class CarryEvent:
    """A single carry event at a specific space-time coordinate."""

    bit_position: int
    timestep: int
    state: CellState


@dataclass
class CarryTrace:
    """Complete space-time record of a binary addition.

    Attributes
    ----------
    a : int
        First operand.
    b : int
        Second operand.
    bit_width : int
        Number of bit positions in the lattice.
    grid : np.ndarray
        2D array of shape (timesteps, bit_width) with CellState values.
        x-axis (columns) = bit position (0 = LSB).
        y-axis (rows) = timestep.
    events : list of CarryEvent
        Flat list of all non-empty events for convenient iteration.
    result : int
        The computed sum (truncated to bit_width).
    """

    a: int
    b: int
    bit_width: int
    grid: np.ndarray
    events: List[CarryEvent] = field(default_factory=list)
    result: int = 0


def _int_to_bits(n: int, width: int) -> np.ndarray:
    """Convert a non-negative integer to a bit array (LSB at index 0)."""
    bits = np.zeros(width, dtype=np.int8)
    for i in range(width):
        bits[i] = (n >> i) & 1
    return bits


def simulate_addition(a: int, b: int, bit_width: int = 32) -> CarryTrace:
    """Simulate binary addition with explicit carry propagation.

    The algorithm proceeds in timesteps.  At timestep 0 we compute the
    initial generate and propagate signals for each bit.  Then carries
    ripple from LSB to MSB one position per timestep, exactly as in a
    ripple-carry adder.

    Parameters
    ----------
    a, b : int
        Non-negative integers to add.
    bit_width : int
        Lattice width (number of bit positions).

    Returns
    -------
    CarryTrace
        Full space-time record of the addition.
    """
    a_bits = _int_to_bits(a, bit_width)
    b_bits = _int_to_bits(b, bit_width)

    # Generate (g) and propagate (p) signals — standard ripple-carry logic.
    # g[i] = a[i] AND b[i]  — a carry is born at position i
    # p[i] = a[i] XOR b[i]  — a carry arriving at i will pass through
    g = a_bits & b_bits
    p = a_bits ^ b_bits

    # The worst case is a carry chain spanning the full width, so we need
    # at most bit_width timesteps (plus the initial step).
    max_steps = bit_width + 1
    grid = np.zeros((max_steps, bit_width), dtype=np.int8)
    events: List[CarryEvent] = []

    # Carry array: carry[i] = 1 if a carry is entering position i at the
    # current timestep.
    carry = np.zeros(bit_width, dtype=np.int8)

    # Timestep 0: record initial generations.
    for i in range(bit_width):
        if g[i]:
            grid[0, i] = CellState.GENERATED
            events.append(CarryEvent(bit_position=i, timestep=0, state=CellState.GENERATED))
            # The generated carry will enter position i+1 at the next step.
            if i + 1 < bit_width:
                carry[i + 1] = 1

    # Subsequent timesteps: propagate carries.
    timestep = 1
    while np.any(carry) and timestep < max_steps:
        next_carry = np.zeros(bit_width, dtype=np.int8)
        for i in range(bit_width):
            if carry[i]:
                if g[i]:
                    # This position already generates — the incoming carry
                    # merges with the local generation (both produce a carry
                    # out).  Mark as generated (it was already marked at t=0
                    # but incoming carry reinforces).
                    grid[timestep, i] = CellState.PROPAGATED
                    events.append(CarryEvent(bit_position=i, timestep=timestep, state=CellState.PROPAGATED))
                    if i + 1 < bit_width:
                        next_carry[i + 1] = 1
                elif p[i]:
                    # Propagate: carry passes through.
                    grid[timestep, i] = CellState.PROPAGATED
                    events.append(CarryEvent(bit_position=i, timestep=timestep, state=CellState.PROPAGATED))
                    if i + 1 < bit_width:
                        next_carry[i + 1] = 1
                else:
                    # Terminate: carry is absorbed (both bits are 0).
                    grid[timestep, i] = CellState.TERMINATED
                    events.append(CarryEvent(bit_position=i, timestep=timestep, state=CellState.TERMINATED))
        carry = next_carry
        timestep += 1

    # Trim unused rows.
    grid = grid[:timestep]

    # Compute result from the standard formula: sum[i] = p[i] XOR carry_in[i].
    # Reconstruct final carry_in for each bit to get the sum.
    result_bits = np.zeros(bit_width, dtype=np.int8)
    c = 0
    for i in range(bit_width):
        result_bits[i] = p[i] ^ c
        c = int(g[i]) | (int(p[i]) & c)
    result = int(sum(int(result_bits[i]) << i for i in range(bit_width)))

    return CarryTrace(
        a=a,
        b=b,
        bit_width=bit_width,
        grid=grid,
        events=events,
        result=result,
    )
