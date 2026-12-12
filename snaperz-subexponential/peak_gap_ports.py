"""Contract all the free rows of a lower arc by its length modulo two."""

from arithmetic_return_family import inverse_sweep
from mass_prefix import project
from peak_gap_graph import Graph, Walk, backward, crossing, forward, pile, reflect
from peak_gap_passage import lift
from peak_gap_release import gap, last
from snaperz import sweep


def port(x, i):
    """Vertex in the original I,J coordinates. Require a lower opening U."""
    h, y = forward(x)
    if gap(y) != 0:
        raise ValueError("the two-port chain needs an opening U")
    if i == 0:
        return pile(reflect(crossing(x)), last(x))
    if i == 1:
        return pile(reflect(y), h+1)
    raise ValueError("port index must be zero or one")


def incoming(v, motion):
    """Identify a chain when entering via I (port 0) or J (port 1)."""
    if len(v) == 1 or gap(v) != (0 if motion else 2):
        return None
    r = last(v)
    u = project(v, len(v)-1)
    if motion:
        if last(sweep(v)) <= r:
            return None
        x = crossing(reflect(u))
        return x if gap(forward(x)[1]) == 0 else None
    if last(sweep(u)) < r-1:
        return None
    return backward(reflect(u))[0]


def fixed_center(midpoint, h, a):
    """The actual left midpoint at the fixed edge halfway along a chain."""
    y = pile(midpoint, h+1)
    if a % 2:
        return pile(inverse_sweep(y), h+2)
    return inverse_sweep(lift(y))


class PortGraph(Graph):
    def __init__(self):
        super().__init__()
        self.chains = 0

    def skip(self, v, motion, wall):
        x = incoming(v, motion)
        if x is None:
            return None
        h, opening = forward(x)
        if wall is not None and h+1 >= wall:
            return None
        self.chains += 1
        arc = self.arc(opening)
        z, e = backward(arc.other)
        d = h-last(x)
        i = int(not motion)
        j = (arc.ticks-i) % 2
        a = (arc.ticks-i)//2
        paid = 2*a
        weight = 2*(paid+(d+1)*(i == 0)+(e+1)*(j == 0))
        visits = paid if h == len(x)-1 else 0
        if x == z and i == j:
            center = fixed_center(arc.center, h, a)
            return v, motion, Walk(v, weight//2, visits//2, center)
        other = port(z, j)
        return other, j == 1, Walk(other, weight, visits, None)
