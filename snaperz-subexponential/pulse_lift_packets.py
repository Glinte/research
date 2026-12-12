"""Erode an entire positive terminal pile after an ascending inverse sweep."""

from dataclasses import dataclass

import snaperz
from arithmetic_return_family import inverse_sweep
from reflection_bridge import contact_reflection_diagonal, tail_suffix_triangle


def ascending_inverse(x):
    """Inverse of the decreasing forward sweep, at arbitrary mass."""
    a = list(x)
    for i in range(len(x)-1):
        if not a[i]:
            continue
        if a[i+1]:
            a[i] += 1
            a[i+1] -= 1
        else:
            a[i+1] = a[i]-1
            a[i] = 1
    return tuple(a)


def pop(x):
    """One packet step, returning the new word and emitted mass."""
    y = ascending_inverse(x)
    if y and y[-1]:
        return y[:-1], y[-1]
    return y, 0


@dataclass(frozen=True)
class Event:
    time: int
    mass: int
    remainder: tuple


def first(x):
    """First positive emission. Return None if the last column stays empty."""
    if not x:
        return None
    y = x
    t = 0
    while True:
        t += 1
        y, c = pop(y)
        if c:
            return Event(t, c, y)
        if y == x:
            return None


def record(x):
    """All emitted (time, mass) pairs and the surviving core width."""
    events = []
    t = 0
    while x:
        e = first(x)
        if e is None:
            break
        t += e.time
        events.append((t, e.mass))
        x = e.remainder
    return tuple(events), len(x)


def layers(x):
    """Contributions of each site level to the controlled distance.

    x is a nonempty Catalan occupancy word in decreasing-sweep coordinates.
    A nonpackable word returns None.
    """
    m = len(x)
    p = max(i for i, a in enumerate(x) if a)
    previous = 0
    out = []
    for i in range(1, p+1):
        events, core = record(x[:i])
        if core:
            return None
        t, c = events[-1]
        height = m-1+t-c
        out.append(height-previous)
        previous = height
    return tuple(out)


def contact_coordinates(x):
    """Inverse contact conjugator, from decreasing-sweep occupancy to A."""
    z = tail_suffix_triangle(x)
    if not z:
        return ()
    y = contact_reflection_diagonal(z)
    for _ in range(len(y)-2):
        y = snaperz.sweep(y)
    return y


def reflect(x, b):
    """Reverse the decreasing sweep and preserve the predicate p >= b."""
    if type(b) is not int or not 1 <= b < len(x):
        raise ValueError("use a nontrivial site threshold")
    z = contact_reflection_diagonal(tail_suffix_triangle(x))
    for _ in range(2*b-2):
        z = snaperz.sweep(z)
    for j in range(1, len(z)-1):
        z = z[:j]+inverse_sweep(z[j:])
    return z


def first_passage(x, b):
    """First strictly future p >= b and its endpoint when starting below b."""
    y = reflect(x, b)
    if any(x[b:]):
        raise ValueError("start below the threshold")
    e = first(y[:b+1])
    if e is None:
        return None
    z = e.remainder+(1,)*e.mass+(0,)*(len(x)-b-e.mass)
    return e.time, reflect(z, b)
