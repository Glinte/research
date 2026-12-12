"""Unique reflected head block, and exact full-gap tests at classified walls."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from peak_gap_kernel import EXPONENTS, reflect, tail_reflect
from snaperz import sweep
from weighted_return import asymptotic_trace, decode, return_step


@dataclass(frozen=True)
class Center:
    state: tuple
    time: int
    period: int
    blocks: int

    @property
    def full_gap_mass(self):
        """Positive mass at the final site when the gap spans the wall."""
        return 0 if any(self.state[1:-1]) else self.state[-1]

    def midpoint_bit(self):
        if sum(self.state) != len(self.state):
            raise ValueError("the pulse midpoint is only defined on the diagonal")
        if self.period % 2:
            return 0
        x = self.state
        for _ in range(self.time - self.period // 2):
            x = inverse_sweep(x)
        return x[-1]


def center(width, mass):
    """Traverse exactly half the head blocks from the root."""
    if not 3 <= width <= mass:
        raise ValueError("expected 3 <= width <= mass")
    y = (mass - 2,) + (0,) * (width - 2)
    elapsed = steps = 0
    while True:
        y, cost = return_step(y)
        elapsed += cost
        steps += 1
        tail = y[1:]
        if sweep(retiming_word_fast(tail)) == tail:
            return Center(decode(y), elapsed, 2*elapsed - sum(tail), 2*steps)


# k -> (first mass covered by the affine branch, head blocks in that lap)
EMPTY_WALLS = {8: (9, 8), 9: (9, 8), 13: (22, 112),
               14: (41, 64), 17: (17, 112)}


def verify_empty_walls():
    """Finite certificates that a full gap never occurs at these walls."""
    for k, (low, steps) in EMPTY_WALLS.items():
        trace = asymptotic_trace(k, steps)
        if (trace["status"] != "formula" or trace["min_mass"] != low
                or trace["returns"] != steps):
            raise AssertionError("incorrect symbolic branch")
        for y in trace["states"][1:]:
            middle = y[1:-1]
            if sum(v.at(low) for v in middle) < 1 or sum(v.slope for v in middle) < 0:
                raise AssertionError("interior occupancy not guaranteed")
        for m in range(k, low):
            x = root = (m,) + (0,) * (k - 1)
            while True:
                x = sweep(x)
                if x == root:
                    break
                if not any(x[1:-1]):
                    raise AssertionError("a finite exception has a full gap")


def full_gap_mass(width, mass):
    """Classified walls. Zero for absence, else the unique terminal mass."""
    if not 3 <= width <= mass:
        raise ValueError("expected 3 <= width <= mass")
    if width in EMPTY_WALLS:
        return 0
    if width - 2 in EXPONENTS:
        k = width - 2
        m = mass - k
        return m - 1 - (-EXPONENTS[k]) % m
    if width - 3 in EXPONENTS:
        k = width - 3
        h = mass - k + 2
        edge = h - 3, h - 1
        for _ in range(6):
            edge = tail_reflect(h, 2*k-1, reflect(h, EXPONENTS[k], edge))
            if edge[1] == h - 1:
                return h - 3 - edge[0]
        raise AssertionError("ternary lap exceeded the bound")
    raise ValueError("unclassified wall")
