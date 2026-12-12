"""Directed active-pull counter using weighted crossings with arbitrary tails."""

from dataclasses import dataclass
from functools import cache

from binary_mass_retiming import retiming_word_fast
from orbit_method_cut import Counter
from orbit_method_wall import cross, mass, physical_tail, tail_digits
from snaperz import sweep
from wall_cut import Cut
from wall_ports import Ports


@dataclass(frozen=True)
class Mark:
    target: tuple[int, ...]
    birth: int
    free: int
    clock: int


def contact_mark(i, contacts):
    """Compute J, B and g by at most m(i) first terminal searches."""
    if any(type(a) is not int or a < 0 for a in i):
        raise ValueError("expected nonnegative address digits")
    q = (1,) + tuple(a+1 for a in i)
    start = sum(q)
    t = pushed = 0
    drops = []
    while q:
        event = contacts.first(q)
        if event is None:
            raise AssertionError("an all-positive starting prefix is admissible")
        t += event.ticks
        q = event.state
        if q[-1] > 1:
            if not drops:
                pushed += 1
            q = q[:-1] + (q[-1]-1,)
        else:
            drops.append(t)
            q = q[:-1]
    partner = tuple(b-a-1 for a, b in reversed(list(zip(drops, drops[1:]))))
    return Mark(partner, start+1-pushed, drops[0]-1-pushed, t)


class Positive(Ports):
    """Use moving-cut searches for bounded addresses at every recursion level."""

    def __init__(self, budget):
        super().__init__()
        self.budget = budget
        self.contacts = Counter(middle=True)
        self.mark = cache(lambda name: contact_mark(name, self.contacts))

    def _birth(self, name):
        if mass(name) <= self.budget:
            m = self.mark(name)
            return m.birth, m.free
        return super()._birth(name)

    def _turn(self, name):
        if mass(name) <= self.budget:
            return self.mark(name).target
        return super()._turn(name)


@dataclass(frozen=True)
class Count:
    period: int
    visits: int
    jumps: int
    crossings: int
    crossed_time: int

    def pulses(self, n):
        if n == 1:
            return 1
        return (1 + self.visits % 2)*self.period - n + 1


class Active(Cut):
    def __init__(self, walls=None):
        super().__init__(walls)
        self.dual = cache(retiming_word_fast)

    def positive(self, i, v):
        """Charge all positive visits, batching injections after saturation."""
        _, free = self.walls.birth(i)
        a = v[0]
        z = (0,) + self.dual(v[1:])
        explicit = min(a, len(z))
        visits = 0
        for _ in range(explicit):
            z = sweep((z[0]+1,) + z[1:])
            visits += z[-1] > 0
        if a > explicit:
            z = z[:-1] + (z[-1]+a-explicit,)
            visits += a-explicit
        z, final = self.power(z, free)
        return (self.walls.turn(i), z), a+free, visits+final

    def advance_directed(self, i, v):
        """One or more consecutive active-pull returns at this cut."""
        b, _ = self.walls.birth(i)
        if mass(i) < b + v[0] - 1:
            k = len(i) + 1
            crossing = cross(i, tail_digits(v[1:]))
            j = crossing.target[:k-1]
            z = physical_tail(crossing.target[k-1:])
            a = b + sum(v) - self.walls.birth(j)[0] - sum(z)
            if a < 1:
                raise AssertionError("missing positive pile at the reflected end")
            other = j, (a,) + z
            # The first injection into (0,E(new tail)) belongs to positive().
            d = crossing.duration - 1
            visits = crossing.visits - int(crossing.terminal > 0)
            crossed = d
        else:
            other, d, visits = self.empty(i, v)
            crossed = 0
        nxt, elapsed, positive = self.positive(*other)
        return nxt, d + elapsed, visits + positive, crossed

    def count(self, total, width, cut):
        if not (all(type(v) is int for v in (total, width, cut))
                and total >= width > cut >= 1):
            raise ValueError("expected total >= width > cut >= 1")
        current = start = (0,) * (cut-1), (total-cut,) + (0,) * (width-cut-1)
        time = visits = jumps = crossings = crossed_time = 0
        while True:
            current, d, c, t = self.advance_directed(*current)
            time += d
            visits += c
            jumps += 1
            crossings += t > 0
            crossed_time += t
            if current == start:
                return Count(time, visits, jumps, crossings, crossed_time)
