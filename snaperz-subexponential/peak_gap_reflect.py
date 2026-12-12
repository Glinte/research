"""Reflected gap events at a shared particle, with one-based ranks."""

from crossing_duality import retiming_word
from snaperz import sweep


def first_gap(z, rank):
    """First positive gap at or after rank, ignoring the sentinel.

    Return the count of particles still in the starting pile and the
    size of the first gap, using zero if the pile is terminal.
    """
    if not 1 <= rank <= len(z) + 1:
        raise ValueError("rank outside the particle range")
    a = 1
    for g in z[rank-1:]:
        if g:
            return a, g
        a += 1
    return a, 0


def reflected_gap(z, rank):
    """The same pair measured in the reflected internal gap word."""
    if not 1 <= rank <= len(z) + 1:
        raise ValueError("rank outside the particle range")
    rest = z[rank-1:]
    a = 1
    for g in rest:
        if g >= 2:
            break
        a += g
    for h, g in enumerate(rest):
        if g != 1:
            return a, h + max(1, g)
    return a, 0


def shared_particle(x, i):
    """Reflect the prefix and suffix separately, overlapping at rank i."""
    n = len(x)
    if not 1 <= i <= n:
        raise ValueError("rank outside the particle range")
    need = i
    for anchor, a in enumerate(x):
        if need <= a:
            break
        need -= a
    prefix = x[:anchor] + (need,) + (0,) * (i-anchor-1)
    suffix = (a-need+1,) + x[anchor+1:]
    for _ in range(i - 1):
        prefix = sweep(prefix)
    left = retiming_word(prefix)
    right = retiming_word(suffix)
    return left[:anchor] + (left[anchor] + right[0] - 1,) + right[1:]
