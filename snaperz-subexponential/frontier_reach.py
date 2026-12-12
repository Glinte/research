"""Finite inverse reach profiles in head/run coordinates. See frontier-reach.md."""

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan, retiming_word
from snaperz import sweep


def reach(x):
    """Rightmost one-based occupied position, or zero."""
    return next((len(x)-i for i, a in enumerate(reversed(x)) if a), 0)


def tower(x):
    """Return a, m, z with I^m x = (a+m,0,z), omitting the zero at n=1."""
    y = catalan(x)
    a = y[0]
    m = next((i for i, b in enumerate(y[1:]) if not b), len(y)-1)
    for _ in range(m):
        y = inverse_sweep(y)
    return a, m, y[2:]


def _flank(z, length):
    """The first length positive injections into (0,z), including head offset."""
    b = (0,) + z
    out = []
    for _ in range(length):
        b = sweep((b[0]+1,) + b[1:])
        out.append(1+reach(b))
    return out


def window(x):
    """Return r(I^t x) for t=0,...,m+n-1 via two injections and a suffix."""
    a, m, z = tower(x)
    e = sum(z)
    out = _flank(z, m)[::-1]
    if e:
        y = z
        out.append(2+reach(y))
        for _ in range(e):
            y = inverse_sweep(y)
            out.append(2+reach(y))
    else:
        out.append(1)
    out.extend(_flank(sweep(retiming_word(z)), a+m-1))
    return tuple(out)


def first_extension(u):
    """First reach of site len(u)+2 from (a,u,0,...), for every a >= 2."""
    u = tuple(u)
    if any(type(b) is not int or b <= 0 for b in u):
        raise ValueError("the run after the head must be positive")
    x = (2,) + u + (0,)*(1+sum(u)-len(u))
    return next(t for t, r in enumerate(window(x)) if r >= len(u)+2)
