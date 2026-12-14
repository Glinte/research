"""Shortening isolated samples by finite site periods, and a packed gap census."""

import argparse
from functools import lru_cache
from typing import NamedTuple

from carry_return_activation import piles
from rank_cover import contacts, step
from rank_gap_tapes import Piece
from rank_window_arcs import packed
from site_periods import shortest


def clip(first, length):
    """Shortest prefix carrying a period block of each finite occupancy word."""
    if length <= 0:
        raise ValueError("positive length required")
    rows = [piles(x) for x in Piece(0, first).rows(length)]
    if len(rows) < length:
        rows += rows[:length-len(rows)]
    return max(map(shortest, zip(*rows)))


class Gap(NamedTuple):
    cut: int
    start: int
    length: int
    row: tuple


def gaps(n, minimum=1):
    """First connected component on an entire genuine packed gap."""
    opened = {}
    for tick, row in enumerate(packed(n), 1):
        mask = contacts(row)
        for a in range(2, n):
            if mask >> a & 1:
                if a in opened:
                    s, x, seen = opened.pop(a)
                    if tick-s < minimum:
                        continue
                    b = next((i for i in range(a+1, n) if not seen >> i & 1), n)
                    if b-a > 1:
                        yield Gap(a, s, tick-s, tuple(j-x[a] for j in x[a:b]))
            elif a not in opened:
                opened[a] = [tick, row, mask]
            else:
                opened[a][2] |= mask


class Orbit(NamedTuple):
    period: int
    peak: int
    longest: int


@lru_cache(maxsize=16384)
def complete(row, length):
    """Report only cycles covered completely, including exact one-lap fits."""
    rows = list(Piece(0, row).rows(length))
    if step(rows[-1]) != row:
        return None
    periods = [shortest(column*2) for column in zip(*map(piles, rows))]
    return Orbit(len(rows), max(x[-1] for x in rows), max(periods))


def census(n, minimum=8):
    count = silent = split = 0
    peak = 0
    example = None
    for gap in gaps(n, minimum):
        orbit = complete(gap.row, gap.length)
        if orbit:
            count += 1
            split += orbit.period > orbit.longest
            if orbit.peak < len(gap.row)-1:
                silent += 1
                if orbit.period > peak:
                    peak = orbit.period
                    example = gap
    return count, silent, split, peak, example


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--minimum", type=int, default=8)
    args = parser.parse_args()
    print("n complete silent split largest_silent example")
    for n in args.width:
        print(n, *census(n, args.minimum), flush=True)
