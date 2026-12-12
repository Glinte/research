"""Refinement of the erasure clock at every particle rank."""

from dataclasses import dataclass

from controlled_peak import positions
from snaperz import sweep


def waits(gaps):
    """Least time to use this gap, in a repeated lap, counting ties at once."""
    p = len(gaps)
    hit = next((t for t, z in enumerate(gaps) if z <= 1), None)
    if hit is None:
        return None
    h = p+hit
    row = [0]*p
    for t in range(p-1, -1, -1):
        row[t] = t if not gaps[t] else h
        if gaps[t] <= 1:
            h = t
    return tuple(row)


def chain(orbit):
    """Yield the ranks' nondecreasing lifts and finally the erasure lift.

    Each row consists of absolute completion times for starting phases
    0 through p-1. A missing row denotes an infinite clock at every phase.
    """
    p = len(orbit)
    n = len(orbit[0])
    rows = [positions(x)+(n,) for x in orbit]
    values = tuple(range(p))
    yield values
    for i in range(n):
        if values is not None:
            g = waits([row[i+1]-row[i] for row in rows])
            values = None if g is None else tuple(values[t % p]+p*(t//p) for t in g)
        yield values


def propagate(labels, x, t):
    """Update rank origins in place, including the final erasure origin.

    Only the head and the gaps greater than one matter.
    """
    p = positions(x)+(len(x),)
    for i, a in enumerate(p):
        if not a:
            labels[i] = t+i
        elif a-p[i-1] <= 1:
            labels[i] = labels[i-1]


@dataclass(frozen=True)
class Shortcut:
    phase: int
    distance: int
    saved: int


def first_shortcut(n):
    """First packed trajectory prefix admitting a strictly shorter A/P path."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    x = (1,)*n
    labels = [0]*(n+1)
    t = n-1
    while not labels[n-1]:
        t += 1
        x = sweep(x)
        propagate(labels, x, t-(n-1))
    saved = labels[n-1]
    return Shortcut(t, t-saved, saved)
