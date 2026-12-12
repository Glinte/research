"""Signed retimings of ordinary Snaperz prefix sums and exact counts."""

from math import comb


def _check(offsets, n):
    if n < 1 or len(offsets) != n-1 or any(type(a) is not int for a in offsets):
        raise ValueError('one integer offset per proper cut required')
    if any(abs(offsets[i]-offsets[i-1]) > 1 for i in range(1, len(offsets))):
        raise ValueError('adjacent offsets differ by more than one')


def _gate(y, i, inverse):
    a, b = y[i], y[i+1]
    if not a:
        return
    if inverse:
        y[i], y[i+1] = (1, a-1) if b == 0 else (a+1, b-1)
    else:
        y[i], y[i+1] = (b+1, 0) if a == 1 else (a-1, b+1)


def retime(x, offsets, *, undo=False):
    """Apply or invert the profile. A common time shift is paid literally."""
    n = len(x)
    _check(offsets, n)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError('nonnegative integers required')
    h = max(offsets, default=0)
    lo = min(offsets, default=0)
    y = list(x)

    def common():
        inverse = (h < 0) != undo
        order = range(n-2, -1, -1) if inverse else range(n-1)
        for _ in range(abs(h)):
            for j in order:
                _gate(y, j, inverse)

    if undo:
        for t in range(lo, h):
            for i, d in enumerate(offsets):
                if d <= t:
                    _gate(y, i, False)
        common()
    else:
        common()
        for t in range(h-1, lo-1, -1):
            for i in range(n-2, -1, -1):
                if offsets[i] <= t:
                    _gate(y, i, True)
    return tuple(y)


def bridge_count(length, mass, height):
    """Nonnegative paths of height increments x_j-1 with the given data."""
    if length <= 0 or height < 0 or mass < 0 or height+mass < length:
        return 0
    count = comb(length+mass-1, length-1)
    if length >= height+2:
        count -= comb(length+mass-1, length-height-2)
    return count


def count(n, samples):
    """Count Catalan inputs with prescribed (cut, time, prefix mass) samples."""
    if type(n) is not int or n < 1:
        raise ValueError('positive n required')
    previous, time, mass = 0, None, 0
    total = 1
    for i, t, s in sorted(samples):
        if any(type(k) is not int for k in (i, t, s)) or not 1 <= i < n:
            raise ValueError('samples must use proper cuts and integer data')
        if time is not None and abs(t-time) > i-previous:
            raise ValueError('no unit-slope interpolation')
        if i == previous:
            if s != mass:
                total = 0
        else:
            total *= bridge_count(i-previous, s-mass, mass-previous) if i <= s <= n else 0
        previous, time, mass = i, t, s
    return total*bridge_count(n-previous, n-mass, mass-previous)
