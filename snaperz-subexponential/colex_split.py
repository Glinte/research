"""Formulas for a missing correction and for truncated colex scans."""

from math import comb

from colex_blocks import apply
from colex_sweep import increment
from depth_layers import depths
from depth_layers import state as occupancy
from rank_contour import move
from snaperz import catalan_number, sweep


def wall(m, k):
    """Ordinary period on m particles in k cells and the extra state flag."""
    if not 1 <= k <= m:
        raise ValueError('bad wall')
    start = (1,)*(k-1)+(m-k+1,)
    target = (1,)*(k-2)+(m-k+2, 0) if k > 1 else None
    x = start
    hits = False
    ticks = 0
    while True:
        hits |= x == target
        x = sweep(x)
        ticks += 1
        if x == start:
            return ticks, hits


def truncated(n, m):
    """Period at width n using just corrections 1,...,m-1."""
    if not 1 <= m <= n:
        raise ValueError('bad cutoff')
    d = n-m
    t, hit = wall(m, m)
    p = t*catalan_number(d+1)
    if d:
        for k in range(m-1, 0, -1):
            if not hit:
                break
            t, hit = wall(m, k)
            h = m+3-k
            size = h*comb(2*d-2+h, d-1)//(2*d-2+h)
            p += t*size
    return p


def join(x, y):
    """First m particles x and a Catalan right factor y with one overlap."""
    return x[:-1]+(x[-1]+y[0]-1,)+y[1:]


def part(y):
    """Ordinary sweep with H_1 removed."""
    return sweep(occupancy(move(depths(y), 1)))


def split_step(x, y, left):
    """Omit just the seam and use an arbitrary word on its left."""
    m = len(x)
    a = apply(increment(x), left)
    if x == (2,)+(1,)*(m-3)+(0, 1) and y[0] > 1:
        raise ValueError('outside two-factor rule')
    return a, sweep(y) if a == (1,)*m else part(y)


def repeats(m, blocks):
    """Period and terminal count when every m-th correction is omitted."""
    if m < 3 or blocks < 1:
        raise ValueError('bad block sizes')
    x = start = (1,)*m
    ticks = visits = 0
    while True:
        if x == (1,)*(m-2)+(2, 0) and blocks > 1:
            raise ValueError('required exclusion fails')
        visits += x[-1]
        x = sweep(x)
        ticks += 1
        if x == start:
            return ticks << (blocks-1), visits << max(0, blocks-2)
