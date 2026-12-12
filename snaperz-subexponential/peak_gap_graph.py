"""One-particle reflection graph with exact lower level restrictions."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from mass_prefix import project
from peak_gap_passage import lift
from peak_gap_release import gap, last
from reflection_bridge import contact_reflection_diagonal as reflect
from snaperz import sweep


def pile(u, r):
    """Add one particle at site r, keeping the previous sites."""
    cells = list(u) + [0]
    cells[r] += 1
    return tuple(cells)


def crossing(x):
    """J on a vertex. The last gap differs from one."""
    if len(x) == 1:
        return x
    return pile(reflect(project(x, len(x)-1)), last(x))


def forward(x):
    """H(x), next vertex of the smaller ordinary sweep."""
    while True:
        y = sweep(x)
        if last(y) <= last(x):
            return last(x), y
        x = y


def backward(y):
    """Previous smaller vertex and the number of advances it made."""
    d = 0
    while True:
        y = inverse_sweep(y)
        if gap(y) != 1:
            return y, d
        d += 1


def column(x, r):
    """Post-U row of width len(x)+1 at level b(x) <= r <= H(x)."""
    u = reflect(x)
    for _ in range(r-last(x)):
        u = inverse_sweep(u)
    return pile(u, r)


def decode(y):
    """Recover the vertex below a post-U row."""
    u = project(y, len(y)-1)
    while True:
        v = sweep(u)
        if last(v) >= last(u):
            return reflect(u)
        u = v


def motion_center(u, peak, ell):
    """Upper left midpoint from a fixed ordinary arc of length ell."""
    z = pile(u, peak+1)
    return z if ell % 2 else inverse_sweep(z)


@dataclass(frozen=True)
class Arc:
    other: tuple
    ticks: int
    center: tuple | None


@dataclass(frozen=True)
class Walk:
    other: tuple
    weight: int
    visits: int
    center: tuple | None


class Graph:
    def __init__(self):
        self.arcs = {}
        self.edges = 0

    def arc(self, y):
        """Q(y), length, and left midpoint on a fixed arc."""
        if y in self.arcs:
            return self.arcs[y]
        if gap(y) != 0:
            z = crossing(y)
            out = Arc(z, 1, inverse_sweep(y) if y == z else None)
        else:
            r = last(y)
            x = decode(y)
            walk = self.walk(x, r)
            z = column(walk.other, r)
            total = 2*r-last(x)-last(walk.other)+2
            if walk.center is None:
                assert walk.weight % 2 == 0
                total += walk.weight//2
            else:
                total += walk.weight
            out = Arc(z, total, walk.center)
        self.arcs[y] = out
        self.arcs[out.other] = Arc(y, out.ticks, out.center)
        return out

    def motion(self, x):
        """The I partner and isolated arc, omitting the two monotone climbs."""
        arc = self.arc(forward(x)[1])
        z, _ = backward(arc.other)
        return Arc(z, arc.ticks, arc.center)

    def skip(self, x, motion, wall):
        """Hook for contracting a chain. Return (new vertex, direction, Walk)."""
        return None

    def walk(self, start, wall):
        """At a finite wall use J first. The packed path starts with I."""
        motion = wall is None
        x = start
        weight = visits = 0
        while True:
            if motion:
                h, y = forward(x)
                if wall is not None and h >= wall:
                    return Walk(x, weight, visits, None)
            self.edges += 1
            jump = self.skip(x, motion, wall)
            if jump is not None:
                x, motion, info = jump
                weight += info.weight
                visits += info.visits
                if info.center is not None:
                    return Walk(start, weight, visits, info.center)
                continue
            if not motion:
                z = crossing(x)
                if z == x:
                    center = inverse_sweep(lift(x))
                    return Walk(start, weight, visits, center)
                x = z
                motion = True
                continue
            arc = self.arc(y)
            z, _ = backward(arc.other)
            ticks = h-last(x)+arc.ticks+h-last(z)+1
            hits = arc.ticks if h == len(x)-1 else 0
            if z == x:
                center = motion_center(arc.center, h, arc.ticks)
                return Walk(start, weight+ticks, visits+hits, center)
            weight += 2*ticks
            visits += 2*hits
            x = z
            motion = False

    def count(self, width):
        """Period, physical visits, pulses, and state at floor(period/2)."""
        if type(width) is not int or width < 1:
            raise ValueError("positive width required")
        if width == 1:
            return dict(period=1, epsilon=0, visits=1, pulses=1, center=(1,))
        out = self.walk((width-1,) + (0,)*(width-2), None)
        epsilon = out.visits % 2
        return dict(period=out.weight, epsilon=epsilon, visits=out.visits,
                    pulses=out.weight*(1+epsilon)-width+1, center=out.center)
