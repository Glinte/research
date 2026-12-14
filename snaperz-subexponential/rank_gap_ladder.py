"""Repeated paths in narrow ranges of the productive prefix graph."""

import argparse
from itertools import accumulate
from typing import NamedTuple

from rank_gap_products import outside
from rank_gap_tapes import scanned


class Pair(NamedTuple):
    length: int
    left: int
    right: int
    starts: tuple[int, int]
    top: int
    exterior: int


def candidates(layout, pieces):
    """Stop following a second copy, as its descendants would be dominated."""
    clocks = outside(layout, pieces)
    for z, start in layout.start.items():
        seen = {z: start}
        stack = [z]
        while stack:
            v = stack.pop()
            t = seen[v]
            for x in layout.children[v]:
                if x in seen:
                    a, b = sorted((t, seen[x]))
                    assert b - a >= layout.span[x]
                    yield Pair(
                        layout.span[x],
                        len(x.row),
                        len(z.row),
                        (a, b),
                        layout.span[z],
                        clocks[z],
                    )
                else:
                    seen[x] = t
                    stack.append(x)
                t += layout.span[x]


def profile(n, pairs, power=0):
    """Maximal repeated spans by allowed rank difference, including empty widths."""
    result = [1] * (n + 1)
    for p in pairs:
        if power and p.exterior < p.top**power:
            continue
        d = p.right - p.left
        result[d] = max(result[d], p.length)
    return list(accumulate(result, max))


def bins(layout, d):
    """Price of specifying the endpoints of every visited width bin."""
    if d < 1:
        raise ValueError("positive bin width required")
    sizes = {}
    for v in layout.span:
        i = (len(v.row) - 1) // d
        sizes[i] = sizes.get(i, 0) + 1
    price = 1
    for m in sizes.values():
        price *= 1 + m * (m + 1) // 2
    return price


def measure(n):
    layout, pieces = scanned(n)
    pairs = list(candidates(layout, pieces))
    spans = profile(n, pairs)
    for d in range(1, n + 1):
        assert layout.period <= len(layout.span) * bins(layout, d) * spans[d]
    best = max(pairs, default=None)
    return (
        n,
        layout.period,
        len(layout.span),
        spans[min(4, n)],
        spans[min(8, n)],
        spans[min(12, n)],
        spans[-1],
        profile(n, pairs, 1)[-1],
        profile(n, pairs, 2)[-1],
    ), best


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="+", type=int)
    args = parser.parse_args()
    print("n p M d4 d8 d12 any exterior exterior2")
    for n in args.widths:
        row, pair = measure(n)
        print(*row, flush=True)
        if pair:
            print(pair, flush=True)
