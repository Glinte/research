"""Interval-cover lower bounds on additive scores and clock potentials."""

from fractions import Fraction
from itertools import pairwise
from math import comb


def _positive(k):
    return type(k) is int and k > 0


def _natural(k):
    return type(k) is int and k >= 0


def _width(n):
    if not _positive(n) or n % 2 or n < 4:
        raise ValueError("use an even width at least four")


def _word(bits):
    bits = tuple(bits)
    if any(not _natural(a) or a > 1 for a in bits):
        raise ValueError("expected binary choices")
    return bits


def ramp(head, bits):
    """Raise selected interior cut heights by one, keeping the head fixed."""
    bits = _word(bits)
    if not _positive(head):
        raise ValueError("positive head required")
    _width(head+len(bits)+1)
    inner = (0,)+bits+(0,)
    return (head,)+tuple(1+v-u for u, v in pairwise(inner))+(0,)*(head-1)


def paired(first, bits, fixed=2):
    """An erodible cube anchored at all ones or one sweep later."""
    bits = _word(bits)
    if first not in (0, 1) or not _positive(fixed):
        raise ValueError("binary anchor and at least one fixed pair required")
    return tuple(x for b in (first,)*fixed+bits for x in (1+b, 1-b))


def tail(r, span, k):
    """Fraction of r-bit supports requiring >k intervals of length span."""
    if not _natural(r) or not _positive(span) or not _natural(k):
        raise ValueError("invalid cover parameters")
    m = r-k*(span-1)
    if m <= k:
        return Fraction()
    return Fraction(sum(comb(m, i) for i in range(k+1, m+1)), 1 << m)


def floor_full(n, k, steps=1):
    """Total squared error floor on the full domain. Zero steps for a score."""
    _width(n)
    if not _natural(k) or not _natural(steps):
        raise ValueError("invalid interaction order or time range")
    span = 2*steps+2
    return sum((tail(r, span, k) for r in range(max(1, steps), n-1)), Fraction())


def floor_paired(n, k, steps=1, fixed=2):
    """Total squared error floor restricted to the two erodible cubes."""
    _width(n)
    if (not _natural(k) or not _natural(steps) or not _positive(fixed)
            or fixed > n//2 or steps > n-3):
        raise ValueError("invalid interaction order, time range or fixed pairs")
    return 2*tail(n//2-fixed, steps+1, k)


def rejects_robust(bound):
    """Check bound >= (sqrt(9/8)+1/4)^2 exactly."""
    return bound >= Fraction(19, 16) and (bound-Fraction(19, 16))**2 >= Fraction(9, 32)
