"""Measure isolated site activations and their exact rank endpoint subset."""

from typing import NamedTuple

from snaperz import sweep


class Endpoint(NamedTuple):
    left: int
    right: int
    core: bool


def endpoints(last, row, tick):
    """Update latest positive times, emit half-open ranges of mass at least two.

    The stack holds blocks in increasing order of latest-time minima.
    Two old minima per block track the entire block and the block
    excluding its final site. A vacant exterior is a strict lower level.
    """
    stack = []
    mass = [0]
    for i, x in enumerate(row + (0,)):
        if i < len(row):
            old = last[i]
            if x:
                last[i] = tick
            now = last[i]
        else:
            old = now = 0

        start = i
        minimum = interior = tick + 1
        while stack and stack[-1][0] > now:
            level, a, prev, inside = stack.pop()
            interior = inside if start == i else min(prev, interior)
            minimum = min(prev, minimum)
            start = a
            if minimum < level and mass[i] - mass[a] >= 2:
                yield Endpoint(a, i, level == tick or interior < level)

        if now:
            if stack and stack[-1][0] == now:
                _, start, prev, _ = stack.pop()
                minimum = min(prev, minimum)
            stack.append((now, start, min(minimum, old), minimum))
        mass.append(mass[-1] + x)


def measure(n, cap=None):
    """Distinct site words, distinct trimmed core words and ticks scanned."""
    if n < 1:
        raise ValueError("positive width required")
    x = (n,) + (0,) * (n - 1)
    last = [0] * n
    sites, core = set(), set()
    t = 0
    while cap is None or t < cap:
        x = sweep(x)
        t += 1
        for a, b, keep in endpoints(last, x, t):
            sites.add(x[a:b])
            if keep:
                while not x[b - 1]:
                    b -= 1
                core.add(x[a:b])
        if x[0] == n:
            break
    return sites, core, t
