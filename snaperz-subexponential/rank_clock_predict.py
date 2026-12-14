"""Predict the last remaining collision count on seven uncharged cuts.

The inputs are the six consecutive adjusted mass differences, and the
seven remaining collision counts in the initial row. Each step takes
constant time. Only the last count is promised to be exact.
"""

from collections.abc import Iterator, Sequence
from itertools import pairwise


def source(c: Sequence[int]) -> tuple[str, int]:
    """Name the rule and the index whose countdown it predicts."""
    for i, d in enumerate(c):
        if d < 0:
            return "negative", i + 1
    for i, (d, e) in enumerate(pairwise(c)):
        if d <= 1 and e == 0:
            return "silent", i + 2
    for j in range(2, len(c)):
        if c[j - 2] and c[j - 1]:
            return "isolated", j + 1
    return "alternating", 2 if c[0] else 3


def propagate(d: int, left: int, right: int) -> int:
    """Update a right countdown with no charge at that cut."""
    if not left:
        return right
    return right - 1 if right else d + left - 1


def predict(c: Sequence[int], initial: Sequence[int]) -> Iterator[int]:
    """Yield the output on each row up to and including the last quiet row."""
    if len(c) != 6 or len(initial) != 7:
        raise ValueError("expected six differences and seven counts")
    rule, k = source(c)
    y = list(initial)
    occupied = bool(y[k - 1])
    born = False
    first = True
    while True:
        yield y[-1]
        for j in range(6, k, -1):
            y[j] = propagate(c[j - 1], y[j - 1], y[j])
        if rule == "negative":
            y[k] = propagate(c[k - 1], initial[k - 1], y[k])
        elif rule == "silent":
            y[k] = max(0, y[k] - 1)
        elif not occupied:
            occupied, born = True, True
        elif y[k]:
            y[k] -= 1
            born = False
        else:
            if first:
                absent = not initial[k - 2]
            elif rule == "isolated":
                absent = born and c[k - 1] == 0
            else:
                # Any later exceptional drop reaches the output too late.
                absent = True
            occupied = absent
            y[k] = c[k - 1] + (c[k - 2] - 1 if absent else 0)
            born = False
        first = False
