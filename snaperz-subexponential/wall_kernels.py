"""The first two positive wall runs from the packed root, at every wall and mass."""

from typing import NamedTuple

from snaperz import sweep

FINITE = (1, 2, 3, 4, 7, 8, 16)
FREE = {1: 0, 2: 1, 3: 0, 4: 5, 7: 0, 8: 15, 16: 435}
CAPS = (None, 434, 431, 430, 423, 4, 1, 420, 405, 14, 11, 10, 3, 4, 1, 1)


class Run(NamedTuple):
    first: int       # first departure state, measured from (1^h,a)
    entry: int       # reentry, in the same time frame
    pile: int        # terminal pile just before the second departure
    last: int | None # second departure state, or an exceptional wait
    offset: int = 0  # exponent of the short all-one suffix in an exceptional wait

    @property
    def outside(self):
        return self.entry - self.first

    @property
    def free(self):
        if self.last is None:
            return None
        return self.last - self.entry + 1 - self.pile


def capacity(h):
    """Finite cap on the second pile, or None for no cap."""
    if type(h) is not int or h < 1:
        raise ValueError("the wall must be positive")
    if h in FINITE:
        return None
    if h % 16:
        return CAPS[h % 16]
    if h == 32:
        return 1421
    if h == 64:
        return 366325
    return 1 if h % 32 else 4413


def runs(h, a):
    """Packed mass h+a, width h+1. All fields but exceptional waits by arithmetic."""
    cap = capacity(h)
    if type(a) is not int or a < 1:
        raise ValueError("the terminal capacity must be positive")
    if cap is None:
        g = FREE[h]
        start = 16 if h == 7 else 2*h+g
        return Run(g, start, a, start+a-1+g)
    b = min(a, cap)
    if h % 2:
        if h % 4 == 1:
            stop = {4: 12, 14: 30, 434: 466 if h == 17 else 450}[cap]
            return Run(0, 2, b, a+1 if a < cap else stop)
        if h % 8 == 3:
            return Run(0, 6, b, 5+b+(a >= cap))
        if h % 16 == 7:
            return Run(0, 16, b, min(a+15, 436))
        tick = 436 if a == 1 else 32
        return Run(0, tick, 1, tick)
    k = min(h & -h, 8)
    g = 435 if not h % 16 else FREE[k]
    start = g+2*k
    if a >= cap:
        return Run(g, start, cap, start+cap-1)
    if a+FREE[k] < cap:
        return Run(g, start, a, start+a-1+FREE[k])
    return Run(g, start, a, None, cap-a)


def exceptional_prefix(h, a):
    """Return time origin and the balanced width-h row for the one remaining wait."""
    row = runs(h, a)
    if not row.offset:
        raise ValueError("not an exceptional input")
    prefix = (1,)*h
    origin = row.entry+a+row.offset-1
    for _ in range(origin):
        prefix = sweep(prefix)
        if prefix[-1]:
            prefix = prefix[:-1]
    suffix = (1,)*(h-len(prefix))
    for _ in range(row.offset):
        suffix = sweep(suffix)
    return origin, prefix+suffix


def complete(h, a):
    """Include the second departure time. May take a long literal wait."""
    row = runs(h, a)
    if row.last is not None:
        return row
    t, y = exceptional_prefix(h, a)
    while True:
        y = sweep(y)
        if y[-1]:
            return row._replace(last=t)
        t += 1


def deletions(h, horizon):
    """One-based ticks of the all-one eroder, used for the finite proof."""
    x = (1,)*h
    out = []
    for t in range(1, horizon+1):
        x = sweep(x)
        if x[-1]:
            out.append(t)
            x = x[:-1]
            if not x:
                break
    return tuple(out)


def driven(deleted, a):
    """Return both departures using only the supplied deletion ticks through 467."""
    x = (a,)
    start = first = None
    for t in range(1, 468):
        y = sweep((1,)*(t in deleted)+x)
        if x[-1] and not y[-1]:
            if first is not None:
                return Run(first, start, x[-1], t-1)
            first = t-1
        if not x[-1] and y[-1]:
            start = t
        x = y
    raise AssertionError("certificate horizon exceeded")


def certificate():
    """Finite reductions for all first bursts and for the complete odd-wall table."""
    assert deletions(32, 467) == deletions(64, 467)
    assert deletions(96, 4864) == deletions(128, 4864)
    seen = set()
    for h in range(1, 64):
        if h in FINITE or not h % 2:
            continue
        ticks = frozenset(deletions(h, 467))
        key = ticks, h % 16, h == 17
        if key in seen:
            continue
        seen.add(key)
        for a in range(1, 470):
            assert driven(ticks, a) == runs(h, a), (h, a)
    for h in range(2, 128, 2):
        if h in FINITE:
            continue
        row = runs(h, 1)
        k = min(h & -h, 8)
        q = row.entry+capacity(h)
        assert deletions(h, q) == tuple(range(row.first+1, row.first+k+1))+(q,)
    for k in (2, 4, 8):
        assert deletions(k, FREE[k]+1) == (FREE[k]+1,)
