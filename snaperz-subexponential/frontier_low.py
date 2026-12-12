"""First return to a small third letter, or independent factors in the two-zero branch."""

from dataclasses import dataclass
from math import comb

from frontier_counter import catalan, require
from frontier_islands import Split, _parse, _shift
from frontier_rotation import carry, triangle, untriangle
from frontier_zero import physical


def _check(w):
    if (len(w) < 4 or any(type(a) is not int or a < 0 for a in w)
            or not min(w[:2]) or not catalan(w)):
        raise ValueError("Catalan code with two initial positive entries and length >= 4 required")


def _g(k, w):
    return untriangle(_shift(triangle(w), k))


def low_step(w):
    """One section step by the low-letter identities, including the high case."""
    w = tuple(w)
    _check(w)
    a, h, b, c = w[:4]
    z = w[4:]
    if b >= 3:
        return (h, b-2)+carry(a+2, w[3:])
    if b == 2:
        return (h, c+2, 0)+_g(2, carry(a, z))
    if b == 1:
        return (h, c+1)+carry(1, carry(a-1, z))
    if a == 1:
        return (h, 1, 0)+_g(5, w[3:])
    if c:
        return (h, c)+carry(2, carry(a-2, z))
    v = carry(a-2, z)
    return (h, v[0]+2, 0, 0)+_g(4, v[1:])


def _end(w):
    m = 2
    while w[m] >= 3:
        m += 1
    return m


@dataclass(frozen=True)
class FrontSplit(Split):
    def core_bound(self, *, cap_five=False):
        """Here only one queue support and one spacing pattern occur."""
        return 2*len(self.core)*comb(self.positive+2*self.live-1, self.live)


def high_split(w):
    """Return a silent core and independent ordinary factors, or None."""
    w = tuple(w)
    _check(w)
    m = _end(w)
    if m == 2 or w[m] or not w[m+1]:
        return None
    z = triangle(w[m+2:])
    r = 2*m-5
    groups = _parse(z)[-r:]
    h = len(z)-r-sum(map(len, groups))
    require(h >= 0 and len(groups) == r)
    core = physical(w[:m+2]+untriangle(z[:h]+(0,)*r), 2)
    require(catalan(core))
    data = FrontSplit(core, tuple(_shift(v, -m-2) for v in groups), m, m+1, h)
    require(data.state() == physical(w, 2))
    return data


def next_low(w):
    """First later visit to a third entry <= 2 and its ordinary duration, or None."""
    w = tuple(w)
    _check(w)
    time = 0
    if w[2] <= 2:
        time = w[0]+4
        w = low_step(w)
    m = _end(w)
    if m == 2:
        return w, time
    x = w[:2]+tuple(a-2 for a in w[2:m])
    tail = w[m:]
    if not tail[0]:
        if tail[1]:
            return None
        tail = (2, 0)+_g(2, carry(x[0], tail[2:]))
    else:
        tail = (tail[0],)+carry(x[0]+2, tail[1:])
    for a in x[1:-2]:
        tail = (tail[0],)+carry(a+2, tail[1:])
    return x[-2:]+tail, time+sum(x[:-2])+4*(m-2)
