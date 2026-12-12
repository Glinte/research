"""Near-maximal gap flanks and capped lap reconstruction."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from peak_gap_cap import bounded_step
from snaperz import sweep


def least_bound(n):
    """Smallest proved cap at this width."""
    if n < 5:
        raise ValueError("width must be at least five")
    return n - 1 - max(k for k in (2, 4, 8, 16) if n >= 2*k+1)


def flank(n, i, j, tail, steps):
    """Row at signed time steps from an isolated head with first gap j."""
    if not (1 <= j <= i < n and abs(steps) <= j-2 and len(tail) == n-j
            and tail[0] and sum(tail) == n-i):
        raise ValueError("invalid isolated head or time")
    x = (i,) + (0,) * (j-1) + tail
    advance = inverse_sweep if steps < 0 else sweep
    for _ in range(abs(steps)):
        x = advance(x)
    return x


def witness(x, i, bound):
    """Check for the suppressed transition on the reachable capped lap.

    At a hit, return (base site j, tail at the ordinary section).
    """
    p = positions(x)
    l, j = p[i-1:i+1]
    if j-l != bound or not l or x[l] < 2:
        return None
    v = x[j:]
    for _ in range(l):
        v = sweep(v)
    if x == flank(len(x), i, j, v, -l):
        return j, v
    return None


@dataclass(frozen=True)
class Triangle:
    period: int
    terminal: int
    site: int
    tail: tuple
    capped_period: int
    capped_terminal: int
    hits: int
    removed_span: int


def triangle_lap(n, i, bound):
    """Compute full (period, visits) and high-gap data on one capped lap.

    If no gap above bound was reached, site=0 and tail=(). Otherwise
    the unique highest event has site and tail at its section anchor.
    """
    if n-i not in (1, 2) or not least_bound(n) <= bound < i:
        raise ValueError("invalid rank or gap bound")
    x = root = (n,) + (0,) * (n-1)
    ticks = visits = count = 0
    first = last = None
    while True:
        visits += x[-1]
        event = witness(x, i, bound)
        if event:
            count += 1
            last = (ticks, visits, x[-1], *event)
            if first is None:
                first = last
        x = bounded_step(x, i, bound)
        ticks += 1
        if x == root:
            break
    if first is None:
        return Triangle(ticks, visits, 0, (), ticks, visits, count, 0)
    a, left, _, j, v = first
    b, right, terminal, site, tail = last
    if j != site or sweep(tail) != v:
        raise AssertionError("last witness does not match the first")
    return Triangle(ticks+a-b+1, visits+left-right+terminal, j, v,
                    ticks, visits, count, b-a)
