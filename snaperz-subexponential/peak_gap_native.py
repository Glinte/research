"""Count native erodible rows with sparse suppressions in each primitive profile."""

from dataclasses import dataclass
from math import gcd

from controlled_peak import positions
from defect_front import front
from snaperz import catalan_number, sweep
from two_cut import contacts


def period_bound(n, budget):
    """The finite bound, also capped by Catalan(n) to avoid large powers."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("positive even width required")
    if type(budget) is not int or budget < 0:
        raise ValueError("expected a nonnegative suppression budget")
    if n == 2:
        return 2
    if budget == 0:
        return 0
    if budget >= n:
        return catalan_number(n)
    r = budget
    short = 2*r*(5*r+4)
    depth = min(n//2-1, r*(2*r+1)+1)
    return min(catalan_number(n), short**(6*r) * (3*r)**depth)


class Timeline:
    """Track the shortest period of the prefix seen so far."""

    def __init__(self):
        self.word = bytearray()
        self.border = []
        self.stalls = [0]

    def append(self, delta):
        letter = 1+delta
        i = len(self.word)
        j = self.border[-1] if i else 0
        while j and letter != self.word[j]:
            j = self.border[j-1]
        if i and letter == self.word[j]:
            j += 1
        self.word.append(letter)
        self.border.append(j)
        self.stalls.append(self.stalls[-1] + (delta == 0))
        return self.stalls[i+1-j]

    def close(self):
        n = len(self.word)
        d = n-self.border[-1]
        if n % d:
            d = n
        return d, self.stalls[d]//2


@dataclass(frozen=True)
class Count:
    period: int
    terminal: int
    rank_periods: tuple
    pairs: tuple

    def growth(self):
        return tuple(v//gcd(u, v) for u, v in zip(self.rank_periods, self.rank_periods[1:]))


def count(state, budget):
    """Return None outside the promise, or exact periods and terminal visits.

    The promise is an erodible word in an alternating even sector, with
    at most budget JJ pairs in each even rank's own primitive timeline.
    """
    state = tuple(state)
    n = len(state)
    old = positions(state)[1::2]
    if n % 2 or front(state) is not None:
        return None
    limit = period_bound(n, budget)
    masks = visits = 0
    profiles = [Timeline() for _ in old]
    x = state
    for p in range(1, limit+1):
        x = sweep(x)
        masks |= contacts(x)
        visits += x[-1]
        new = positions(x)[1::2]
        for t, u, v in zip(profiles, old, new):
            if t.append(v-u) > 2*budget:
                return None
        old = new
        if x == state:
            if masks != (1 << (n+1))-1:
                return None
            periods, pairs = zip(*(t.close() for t in profiles))
            if max(pairs) > budget:
                return None
            return Count(p, visits, periods, pairs)
    return None
