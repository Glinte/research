"""Reconstruct collision masks from clipped interval XORs on sample gaps."""

from collections.abc import Mapping, Sequence
from itertools import pairwise

from rank_block_snapshots import interior


def observation(
    first: Sequence[int], reverse: Sequence[int], a: int, b: int, gap: int, bound: int
) -> int:
    """Pack gap and two interval XORs in disjoint fields, low bits first."""
    if len(first) != len(reverse) or not 0 <= a < b <= len(first):
        raise ValueError("invalid spatial interval")
    if not 1 <= gap <= bound:
        raise ValueError("invalid sample gap")
    s = bound.bit_length()
    value = gap
    for i in range(a, b):
        value ^= (min(gap, first[i]) << s) | (min(gap, reverse[i]) << (2 * s))
    return value


def masks(
    n: int, edge: int, bound: int, readings: Mapping[int, int]
) -> list[tuple[int, int]]:
    """Each cut is measured against the same reference. Return (M, N) pairs."""
    if not 1 <= edge < n or bound < 1:
        raise ValueError("invalid edge or sample bound")
    s = bound.bit_length()
    mask = (1 << s) - 1
    d = readings[edge] & mask
    if not 1 <= d <= bound:
        raise ValueError("invalid sample gap")
    left = max(0, edge - d)
    right = min(n, edge + d)
    data = [readings[i] for i in range(left, right + 1)]
    if any((v & mask) != d for v in data):
        raise ValueError("inconsistent sample gaps")
    packed = [a ^ b for a, b in pairwise(data)]

    def expand(shift):
        row = tuple((v >> shift) & mask for v in packed)
        row = (0,) * (left - (edge - d)) + row + (0,) * (edge + d - right)
        bits = []
        for margin in range(d, 0, -1):
            bits.append(int(row[margin - 1] > 0 and row[margin] > 0))
            if margin > 1:
                row = interior(n, edge - margin, row)
        return bits

    return list(zip(expand(s), reversed(expand(2 * s)), strict=True))
