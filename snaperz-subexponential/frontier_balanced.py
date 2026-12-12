"""Balanced silent Snaperz blocks with a capacity-one carrier at the last zero."""

from dataclasses import dataclass
from functools import cache

from frontier_box_jump import finish
from frontier_carrier import count as carrier_count
from frontier_carrier_jump import seek
from frontier_rotation import Count, decode
from snaperz import sweep


# Bound on individual boxes -> (mass per carried unit, sweep exponent).
PORTS = {1: (1, 5), 2: (1, 23), 3: (2, 3299), 4: (2, 145259), 5: (2, 1668599)}


def packed_period(m):
    if not 1 <= m <= 11:
        raise ValueError("the port check needs only widths one through eleven")
    state = root = (m,) + (0,)*(m-1)
    for p in range(1, 65):
        state = sweep(state)
        if state == root:
            return p
    raise AssertionError("packed port period exceeds 64")


@cache
def port(bound):
    delta, h = PORTS[bound]
    if h % 3 != 2:
        raise AssertionError("nonintegral spacing")
    for j in range(1, bound+1):
        m = 1+delta*j
        if (h+m-delta) % packed_period(m):
            raise AssertionError("failed port congruence")
    return delta, h


@dataclass(frozen=True)
class Balanced:
    q: int
    multiplicities: tuple

    def __post_init__(self):
        if (not self.multiplicities or len(self.multiplicities) not in PORTS
                or any(type(a) is not int or a < 1 for a in self.multiplicities)):
            raise ValueError("one through five positive multiplicities required")
        if type(self.q) is not int or self.q < 2*sum(self.multiplicities)+1:
            raise ValueError("too few boxes for this partition")

    @property
    def load(self):
        return sum(i*a for i, a in enumerate(self.multiplicities, 1))

    @property
    def spacing(self):
        return (port(len(self.multiplicities))[1]-2)//3

    @property
    def width(self):
        delta, _ = port(len(self.multiplicities))
        return (self.spacing+3)*self.q-self.spacing+delta*self.load

    @property
    def cap(self):
        delta, _ = port(len(self.multiplicities))
        return 5+delta*len(self.multiplicities)

    def boxes(self):
        active = tuple(z for i, a in enumerate(self.multiplicities, 1)
                       for _ in range(a) for z in (i, 0))
        return (0,) + active + (0,)*(self.q-len(active)-1)

    def code(self, state=None):
        """Encode a reached active phase, defaulting to the initial one."""
        if state is None:
            state = (0,) + self.boxes()
        delta, _ = port(len(self.multiplicities))
        c, v = state[0], state[1:]
        d = 2*self.q-2+delta*self.load
        w = []
        for u in v[:-1]:
            w.append(3+delta*u)
            w.extend([1]*self.spacing)
        w.extend((0, 1+delta*v[-1], delta*c))
        return tuple(w) + (0,)*(d-1)

    def state(self):
        return (1,) + decode(self.code())

    def count(self):
        delta, h = port(len(self.multiplicities))
        lap = carrier_count(0, self.boxes())
        units, rem = divmod(lap.length*self.load-lap.pickups, self.q)
        if rem:
            raise AssertionError("nonintegral box moment")
        return Count((h+3)*lap.length+delta*units, 0,
                     (self.spacing+1)*lap.length, "balanced carrier")

    def at(self, time):
        """Ordinary state and visit counts at binary time, with whole laps included."""
        delta, h = port(len(self.multiplicities))

        def price(t, u):
            return (h+3)*t+delta*u

        prefix = seek(0, self.boxes(), time, price)
        w = self.code(prefix.state)
        remainder = time-price(prefix.ticks, prefix.popped)
        steps = (self.spacing+1)*prefix.ticks
        result = finish(w, remainder, 0, steps, self.spacing)
        if result.terminal_ones:
            raise AssertionError("a silent carrier visited its terminal")
        return result


def quadratic(q, a, b):
    """Primitive period in the two-size case."""
    x = Balanced(q, (a, b))
    return (26*(q+1)+x.load)*(2*q+1-2*x.load)+54*b
