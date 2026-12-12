"""Terminal-one and terminal-two first returns, closed under removal of a site."""

from dataclasses import dataclass
from functools import lru_cache

from crossing_duality import retiming_word
from peak_gap_code import decode, descend
from reverse_erasure import dual
from snaperz import sweep


def slack(u):
    return sum(u)-len(u)


def lift(u, s, h=1):
    return u+(s+h-slack(u),)


def reverse(u, s):
    """Common reversor on prefixes of length j and surplus at most s."""
    if not s:
        return dual(u)
    x = lift(u, s)
    for _ in range(len(u)+s):
        x = sweep(x)
    return retiming_word(x)[:-1]


def literal(u, s, h):
    """Direct control for any positive threshold."""
    x = lift(u, s, h)
    t = 0
    while True:
        t += 1
        x = sweep(x)
        if x[-1] >= h:
            return x[:-1], t


class Thresholds:
    """Optional cache is local to this instance. Inputs are admissible words."""

    def __init__(self, cache_size=0):
        self.hit = lru_cache(cache_size)(self._hit)

    def _hit(self, u, s, h):
        if h not in (1, 2) or s < slack(u) or s < 0:
            raise ValueError("invalid threshold or surplus bound")
        if not u:
            return (), 1
        v, drop = descend(u)
        if not drop:
            return v, 1
        if h == 1:
            w, cost = self.hit(v, s, 2)
            return lift(w, s), 1+cost
        cost = 1
        while True:
            v, a = self.hit(v, s+1, 2)
            v, b = self.hit(v, s+1, 1)
            cost += a+b
            if slack(v) <= s:
                return lift(v, s), cost

    def edge(self, u, s, h):
        """One of two involutions with its symmetric weight."""
        if h == 1:
            return self.hit(reverse(u, s), s, 1)
        w, d = self.hit(u, s, 2)
        return reverse(w, s), d


@dataclass(frozen=True)
class Count:
    period: int
    visits: int
    runs: int
    end_color: int
    end_weight: int

    def pulses(self, n):
        return (1+(self.visits % 2))*self.period-n+1


def count(n, table=None):
    """Path of terminal runs between reflection-fixed endpoints, n>=2."""
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    if table is None:
        table = Thresholds()
    x = decode((1,)*(n-2))
    weight = [0, 0, 2*n-3]
    runs = 1
    h = 1
    while True:
        y, cost = table.edge(x, 0, h)
        if x == y:
            weight[h] += cost
            return Count(sum(weight), weight[1], runs, h, cost)
        runs += 1
        weight[h] += 2*cost
        x = y
        h = 3-h
