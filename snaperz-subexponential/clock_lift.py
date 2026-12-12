"""One eroder proves how long an entire family avoids completion endpoints."""

from dataclasses import dataclass

from prefix_ages import next_ages
from snaperz import sweep


@dataclass(frozen=True)
class Window:
    width: int
    horizon: int
    remaining: int
    oldest: int
    gap: int


def window(width, horizon):
    """Certify a gap before a root or a section, or None after loss."""
    if type(width) is not int or width < 1:
        raise ValueError("positive width required")
    if type(horizon) is not int or horizon < 0:
        raise ValueError("nonnegative horizon required")
    x = (1,)*width
    ages = {i: 0 for i in range(width+1)}
    for t in range(1, horizon+1):
        y = sweep(x)
        x = y[:-1] if y[-1] else y
        ages = next_ages(ages, x)
        if not x or ages[len(x)] != t:
            return None
    oldest = min(k for k, age in ages.items() if k and age == horizon)
    gap = min([horizon+1]+[horizon-age for k, age in ages.items()
                           if k and age < horizon])
    return Window(width, horizon, len(x), oldest, gap)


def gap_at_width(n):
    """Gap from a single width, stopping as soon as the root is certified.

    The first positive value of t-w(A^t O_n) is the exact distance from
    the root to the preceding completion image. Return min(distance,n).
    """
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    x = (1,)*n
    ages = {i: 0 for i in range(n+1)}
    t = 0
    while True:
        t += 1
        x = sweep(x)
        ages = next_ages(ages, x)
        if ages[n] < t:
            return min(n, t-ages[n])
        if t >= n-1 and all(t-age >= n or age == t for age in ages.values()):
            return n


def section(x, b):
    """Positive head with b following zeros, or a full root at width b."""
    if len(x) < b or b < 1:
        return False
    return x[0] == b if len(x) == b else x[0] > b and not any(x[1:b+1])
