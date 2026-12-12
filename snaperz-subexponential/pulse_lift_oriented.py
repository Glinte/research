"""Oriented rank sweeps for every delayed corner offset.

The bit at a site indicates whether it occurs in the increasing part
of an interval's cycle. Complement all bits to invert the local cycles.
"""

from dataclasses import dataclass
from math import gcd


@dataclass(frozen=True)
class Leg:
    endpoint: tuple
    steps: int
    terminals: int


def _distances(bits):
    """Distances to the strictly next set bit, truncated to one motif."""
    n = len(bits)
    jump = [n]*n
    following = 3*n
    for i in reversed(range(2*n)):
        if i < n:
            jump[i] = min(n, following-i)
        if bits[i % n]:
            following = i
    return tuple(jump)


class Order:
    def __init__(self, bits):
        self.bits = tuple(bits)
        if not self.bits or any(x not in (0, 1) for x in self.bits):
            raise ValueError("use a nonempty binary motif indexed from zero")
        self.k = k = len(self.bits)
        self.s = 1+sum(self.bits)
        self.following, self.preceding = [], []
        self.prefix, self.sites = [], []
        for reverse in (False, True):
            flags = [self.flag(i, reverse) for i in range(k)]
            self.following.append(_distances(flags))
            back = _distances([1-flags[-i] for i in range(k)])
            self.preceding.append(tuple(back[-i] for i in range(k)))
            counts, positions = [0], []
            for i in range(1, k+1):
                if flags[i % k]:
                    positions.append(i)
                counts.append(len(positions))
            self.prefix.append(counts)
            self.sites.append(positions)

    def flag(self, a, reverse=False):
        return self.bits[a % self.k] ^ int(reverse)

    def level(self, a, reverse=False):
        """Number of increasing sites in [1,a] for this direction."""
        q, r = divmod(a, self.k)
        table = self.prefix[reverse]
        return q*table[-1]+table[r]

    def _select(self, e, reverse):
        if e == 0:
            return 0
        sites = self.sites[reverse]
        q, r = divmod(e-1, len(sites))
        return q*self.k+sites[r]

    def move(self, x, a, b, reverse=False):
        """Advance x through the oriented cycle of [a,b], or fix it above b."""
        if x > b or a == b:
            return x
        if x == a or (x < b and self.flag(x, reverse)):
            return min(b, x+self.following[reverse][x % self.k])
        return max(a, x-self.preceding[reverse][x % self.k])

    def sweep(self, x, reverse=False, wall=None):
        """The rank permutation. A backwards sweep reverses the rank order."""
        if wall is None:
            wall = self.k*(len(x)-1)
        y = list(x)+[wall]
        ranks = range(1, len(x))
        for j in reversed(ranks) if reverse else ranks:
            a = y[j-1]
            y[j] = self.move(y[j], a, min(y[j+1], a+self.k), reverse)
        return tuple(y[:-1])

    def _power(self, x, t, reverse):
        for _ in range(abs(t)):
            x = self.sweep(x, reverse ^ (t < 0))
        return x

    def _leg(self, target, ticks, wait, reverse):
        bound = self.k*(len(target)-1)
        visits = (1+wait if target[-1] == bound and self.flag(bound, reverse)
                  else 0)
        return Leg(target, ticks, visits)

    def up(self, x, reverse=False):
        """From a bottom section to a top section in the selected direction."""
        a = x[-1]
        first = self.flag(a, reverse)
        h = self.level(self.k, reverse)
        offset = h-self.level(a, reverse)
        v = self.sweep(x, reverse, a) if first else x
        z = self._power(v, offset, reverse)
        d = 0
        while self.level(z[-1], reverse) > d:
            z = self.sweep(z, reverse)
            d += 1
        wait = 0
        while self.level(z[-1], reverse) < d:
            z = self.sweep(z, reverse)
            wait += 1
        return self._leg(z, first+offset+d+wait, wait, reverse)

    def undo_up(self, target, reverse=False):
        """Invert the selected upward leg, with the original leg's weights."""
        h = self.level(self.k, reverse)
        d = self.level(target[-1], reverse)
        wait = 0
        v = target
        while True:
            z = self.sweep(v, not reverse)
            if self.level(z[-1], reverse) >= d:
                break
            v = z
            wait += 1
        v = self._power(v, -d-h, reverse)
        e = 0
        while self.level(v[-1], reverse) > e:
            v = self.sweep(v, reverse)
            e += 1
        if self.level(v[-1], reverse) == e and not self.flag(v[-1], reverse):
            x = v
            first = 0
        else:
            x = self.sweep(v, not reverse, self._select(e, reverse))
            first = 1
        weight = self._leg(target, first+h-e+d+wait, wait, reverse)
        return Leg(x, weight.steps, weight.terminals)

    def section(self, x):
        """First positive bottom return, omitting the appended particle."""
        first = self.up(x)
        second = self.undo_up(first.endpoint, True)
        return Leg(second.endpoint, first.steps+second.steps,
                   first.terminals+second.terminals)

    def lap(self, m):
        if type(m) is not int or m < 2:
            raise ValueError("at least two particles required for a tie")
        x = root = (0,)*(m-1)
        t = v = 0
        while True:
            edge = self.section(x)
            x = edge.endpoint
            t += edge.steps
            v += edge.terminals
            if x == root:
                return t, v


def three_return(k, s, a):
    """Next (0,0,a') and clock in the original G(k,s) coordinates."""
    if not (k >= 1 and 1 <= s <= k+1 and 0 <= a <= k):
        raise ValueError("use k>=1, 1<=s<=k+1 and 0<=a<=k")
    z = (a-s+1) % (k+1)
    d = (s-1-z) % (k+1)
    return k-d, 1+2*z+d


def three(k, s, a=0):
    """Three particles, return (number of orbits, period, terminal visits).

    The orbit is selected by the section point (0,0,a) in G(k,s).
    """
    if not (k >= 1 and 1 <= s <= k+1 and 0 <= a <= k):
        raise ValueError("use k>=1, 1<=s<=k+1 and 0<=a<=k")
    m = k+1
    g = gcd(m, 2*s-1)
    r = a % g
    residue = (r-s+1) % g
    period = (m//g)*(3*m-g+4*residue-2*r)//2
    return g, period, (m if (r-s+2) % g == 0 else 0)
