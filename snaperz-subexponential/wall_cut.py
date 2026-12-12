"""Reflected first returns at any fixed physical cut, using wall matchings."""

from dataclasses import dataclass
from functools import cache

from crossing_duality import retiming_word
from snaperz import sweep
from wall_ports import Ports


@dataclass(frozen=True)
class CutCount:
    period: int
    visits: int
    pulls: int

    def pulses(self, n):
        """For the equal mass and width case, n >= 2."""
        return (1+self.visits % 2)*self.period - n + 1


class Cut:
    def __init__(self, walls=None):
        self.walls = Ports() if walls is None else walls
        self.square = cache(self._square)
        self.dual = cache(retiming_word)

    def _square(self, z, bit):
        if not bit:
            w = sweep(z)
            return w, int(bool(w and w[-1]))
        v, left = self.square(z, bit-1)
        w, right = self.square(v, bit-1)
        return w, left+right

    def power(self, z, t):
        """Apply t sweeps and count positive final cells after each tick."""
        count = 0
        while t:
            bit = t.bit_length()-1
            z, n = self.square(z, bit)
            count += n
            t -= 1 << bit
        return z, count

    def empty(self, i, v):
        """The W side. Clear the first site, then wait for its next input."""
        b, _ = self.walls.birth(i)
        m = b+v[0]-1
        j, d = self.walls.outside(m, i)
        a = m-self.walls.birth(j)[0]+1
        z, visits = self.power(v[1:], d-1)
        return (j, (a,)+self.dual(z)), d-1, visits

    def positive(self, i, v):
        """The Q side. Inject into the suffix and advance the free interval."""
        _, g = self.walls.birth(i)
        a = v[0]
        z = (0,)+self.dual(v[1:])
        visits = 0
        for _ in range(a):
            z = sweep((z[0]+1,)+z[1:])
            visits += z[-1] > 0
        z, free = self.power(z, g)
        return (self.walls.turn(i), z), a+g, visits+free

    def advance(self, i, v):
        (j, z), d, e = self.empty(i, v)
        nxt, g, f = self.positive(j, z)
        return nxt, d+g, e+f

    def count(self, mass, width, cut):
        """All positive pulls of the packed lap at site cut, numbered from zero."""
        if (not all(type(n) is int for n in (mass, width, cut))
                or not 1 <= cut < width <= mass):
            raise ValueError("need integer mass >= width > cut >= 1")
        state = (0,)*(cut-1), (mass-cut,) + (0,)*(width-cut-1)
        steps = visits = pulls = 0
        flip = True
        while True:
            x, d, e = self.empty(*state)
            y, g, f = self.positive(*state)
            steps += d+g
            visits += e+f
            pulls += 1
            nxt = y if flip else x
            if nxt == state:
                return CutCount(steps, visits, pulls)
            state = nxt
            flip = not flip
