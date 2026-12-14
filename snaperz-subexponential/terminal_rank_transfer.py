"""Rank contacts and the activated interval of a passage of terminal atoms."""

from arithmetic_return_family import inverse_sweep
from snaperz import sweep
from terminal_passage import f
from terminal_table import row


def positions(x):
    return tuple(i for i, a in enumerate(x) for _ in range(a))


def gaps(x):
    p = positions(x)
    return tuple(b-a for a, b in zip(p, p[1:]))


def occupancy(g):
    """Catalan occupancy row from its internal gaps."""
    x = [1]+[0]*len(g)
    q = 0
    for i, d in enumerate(g, 1):
        q += d
        if d < 0 or q > i:
            raise ValueError("invalid Catalan gaps")
        x[q] += 1
    return tuple(x)


def contacts(x, horizon, inverse=False):
    """First contact on each gap from time zero, with horizon+1 for misses."""
    g = gaps(x)
    seen = [None]*len(x)
    step = inverse_sweep if inverse else sweep
    for t in range(horizon+1):
        for i, a in enumerate(x):
            if a and seen[i] is None:
                seen[i] = t
        if t < horizon:
            x = step(x)
    q = 0
    result = []
    for d in g:
        q += d
        time = 0 if d <= 1 else seen[q-1]
        result.append(horizon+1 if time is None else time)
    return tuple(result)


def shifted(v):
    x = row(v)
    return sweep(x[:-1] if v.lower else x)


def rank_slice(p):
    """Return left mass, right mass and the shifted row of the shortened start."""
    x = shifted(p.start)
    s = len(p.start.turn.z)+1
    d = p.ticks+f(p.end)-1
    a, b = 0, len(x)
    for i, t in enumerate(contacts(x, d), 1):
        if i < s and t > d-i:
            a = i
        if i >= s and t >= p.ticks:
            b = i
            break
    return a, len(x)-b, occupancy(gaps(x)[a:b-1])
