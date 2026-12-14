"""Silence polynomials by joining a forward record to an inverse window."""

from collections import Counter

from cut_reflection import inverse_sweep
from erasure_polynomials import records
from queue_cycles import drive
from snaperz import states, sweep


def tail(row):
    """Remove the first prime of a nonempty Catalan row."""
    excess = 0
    for i, count in enumerate(row):
        excess += count-1
        if not excess:
            return row[i+1:]
    raise ValueError("a nonempty Catalan row is required")


def first(x, k):
    for t in range(k):
        if x and x[-1]:
            return t
        x = inverse_sweep(x)
    return k


def correction(x, k):
    """Weight of a Catalan row in the signed inverse of the covered series."""
    if not x:
        return 1
    return int(first(x, k) == k) - int(first(tail(x), k) == k)


def changes(k):
    """All nonzero changes of a correction, at the new window lengths."""
    for n in range(1, k+1):
        for x in states(n):
            a, b = first(x, k), first(tail(x), k)
            if a != b:
                if a < k:
                    yield a+1, x, -1
                if b < k:
                    yield b+1, x, 1


def propagate(k):
    """Generate the same changes by three signed transitions per word."""
    layer = {(1,): -1}
    for j in range(1, k+1):
        following = Counter()
        for x, weight in layer.items():
            yield j, x, weight
            if j == k:
                continue
            y = sweep(x)
            if not y[-1]:
                following[y] += weight
                following[(1,)+y] -= weight
            z = sweep((1,)+x)
            if not z[-1]:
                following[z] += weight
        layer = {x: c for x, c in following.items() if c}


def join(h, k):
    """Return delta_h through delta_(h+k), ascending coefficients."""
    q = records(h)
    rows = [Counter() for _ in range(k+1)]
    for j, x, weight in propagate(k):
        for v, poly in q.items():
            if not any(drive(x, v)):
                for degree, coeff in enumerate(poly, len(x)):
                    rows[j][degree] += weight*coeff
    result = [q[(0,)*h]]
    for j in range(1, k+1):
        old = result[-1]+(0,)
        result.append(tuple(c + rows[j][i] for i, c in enumerate(old)))
    return result
