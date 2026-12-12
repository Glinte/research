"""Exact simultaneous forward and backward stopped path counts."""

from functools import lru_cache
from itertools import product
from math import comb

from peak_gap_code import decode
from peak_gap_fibre import stopped_path
from peak_gap_graph import reflect
from peak_gap_release import last
from snaperz import sweep


def ballot(width, mass):
    """Weak words whose suffix masses do not exceed suffix lengths."""
    if not 0 <= mass <= width:
        return 0
    return (width-mass+1)*comb(width+mass+1, mass)//(width+mass+1)


@lru_cache(maxsize=32)
def marker_counts(delay, run):
    """Count length-j marker prefixes reaching zero with the given run."""
    counts = [0]*(delay+1)
    for bits in product((0, 1), repeat=delay):
        u = decode(bits)
        if all(u[:run]):
            counts[len(u)] += 1
    return tuple(counts)


def high(k, d, q, p, delay):
    """Head requirement q+1 exceeds the delay."""
    if q < delay:
        raise ValueError("use a head threshold above the delay")
    total = 0
    for j, count in enumerate(marker_counts(delay, min(p+1, delay))):
        extra = k-q-delay+j-max(0, p-j)
        total += count*ballot(k+d-j, extra)
    return total


def cone(k, d, q, p, delay):
    """Run requirement p+1 and the input cone both fit in delay+1."""
    if p > delay:
        raise ValueError("run longer than the cone")
    size = min(k+d, delay+1)
    cap = q+delay+1

    def visit(prefix, mass, saturated):
        i = len(prefix)
        if i < size:
            low = max(int(i <= p), i+2-d-mass)
            top = min(cap, k+1-mass)
            return sum(visit(prefix+(a,), mass+a, saturated+(a == cap))
                       for a in range(low, top+1))
        v = prefix
        for _ in range(delay):
            v = sweep(v)
        if v[0] <= q:
            return 0
        return ballot(k+d-size+saturated, k+1-mass)

    return visit((), 0, 0)


def count(k, d, q, p, delay):
    """Width k+d, mass k+1. Require run p+1, then head q+1."""
    if min(k, d-1, q, p, delay) < 0:
        raise ValueError("nonnegative parameters and d>=1 required")
    if k < max(q, p):
        return 0
    if p > q:
        q, p = p, q
    if not p:
        return ballot(k+d, k-q)
    if q >= delay:
        return high(k, d, q, p, delay)
    return cone(k, d, q, p, delay)


def between(x, k, forward, backward):
    """Count ordinary extensions of x realizing both prescribed paths."""
    left = stopped_path(x, forward)
    right = stopped_path(reflect(x), backward)
    return count(k, len(x)-last(x), left.extra, right.extra,
                 left.idle+right.idle)
