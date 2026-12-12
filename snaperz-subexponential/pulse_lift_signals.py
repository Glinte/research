"""All-prefix ages and controlled-distance signals on the ordinary sweep."""

from dataclasses import dataclass

import snaperz
from arithmetic_return_family import inverse_sweep


def age(x):
    """Reverse age at an arbitrary nonempty positive-head prefix, if finite."""
    paid = 0
    anchor = x
    while len(x) > 1:
        if x[-1]:
            x = x[:-1]
            anchor = x
        else:
            x = inverse_sweep(x)
            paid += 1
            if x == anchor:
                return None
    return paid+1-x[0]


def update(origins, x, s):
    """In-place propagation at site time s. Read only the head and support."""
    origins[0] = s+x[0]-1
    for j in range(1, len(x)):
        if x[j]:
            origins[j] = origins[j-1]


@dataclass(frozen=True)
class Signal:
    site_time: int
    rank_time: int
    last: int
    origin: int
    distance: int


def signals(n):
    """One canonical lap of controlled distances, in increasing rank time."""
    if type(n) is not int or n < 2:
        raise ValueError("use a width of at least two")
    x = (n,)+(0,)*(n-1)
    origins = [None]*n
    s = h = 0
    while True:
        x = snaperz.sweep(x)
        s += 1
        update(origins, x, s)
        r = max(i for i, a in enumerate(x) if a)
        for i in range(h, r+1):
            t = s+i-1
            yield Signal(s, t, i, origins[r], t+n-1-origins[r])
        if r == 0:
            return
        h = r


def weights(n):
    """Return period, terminal count, controlled weights and coarsened weights.

    Each weight list starts with the entire increment at the first event
    satisfying the relevant boundary test. Zero increments are omitted.
    """
    visits = 0
    prior = first = terminal = None
    controlled = []
    coarse = []
    for z in signals(n):
        if prior is not None and prior != z.origin:
            controlled.append(z.origin-prior)
        prior = z.origin
        if z.last == n-1:
            visits += 1
            if first is None:
                first = z.origin
            elif terminal != z.origin:
                coarse.append(z.origin-terminal)
            terminal = z.origin
    period = z.rank_time+1
    controlled.insert(0, period+n-1-prior)
    if first+period > terminal:
        coarse.insert(0, first+period-terminal)
    return period, visits, tuple(controlled), tuple(coarse)
