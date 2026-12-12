"""Reconstruct native centres by matching at successively smaller ranks."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from cut_time_releases import _last as position
from mass_prefix import project
from reflection_bridge import contact_reflection_diagonal as reflect
from snaperz import sweep


def pile(u, r):
    """Add the last two particles together at absolute position r."""
    cells = list(u) + [0, 0]
    cells[r] += 2
    return tuple(cells)


def crossing(x):
    """The J edge of the release graph in width len(x)+2."""
    if len(x) == 2:
        return x
    return pile(reflect(project(x, len(x)-2)), position(x))


def advance(x):
    """Follow D up to the first U. Return the crest H and sigma(x)."""
    while True:
        y = sweep(x)
        if position(y) < position(x):
            return position(x), y
        x = y


def retreat(y):
    """Inverse sigma on post-U rows."""
    while True:
        y = inverse_sweep(y)
        if y[position(y)] >= 2:
            return y


def column(x, r):
    """C(x,r) at absolute level b(x) <= r <= H(x)+1."""
    u = reflect(x)
    for _ in range(r-position(x)):
        u = inverse_sweep(u)
    return pile(u, r)


def decode(y):
    """Inverse C. Return None on an isolated post-U row."""
    if len(y) == 2:
        return None
    r = position(y)
    u = project(y, len(y)-2)
    if position(u) != r:
        if position(u) != r-2 or position(sweep(u)) < position(u):
            return None
        u = sweep(u)
    while True:
        v = sweep(u)
        if position(v) > position(u):
            return reflect(u)
        u = v


def crossing_center(x):
    """K-fixed width len(x)+2 centre of a fixed J edge."""
    r = position(x)
    return inverse_sweep(inverse_sweep(x[:r+1]+(1, 1)+(0,)*(len(x)-1-r)))


def motion_center(u, peak, half):
    """K-fixed width len(u)+2 centre of a fixed I edge."""
    cells = list(u) + [0, 0]
    cells[peak+1] += 1
    cells[peak+1+(half % 2 == 0)] += 1
    return inverse_sweep(cells)


@dataclass(frozen=True)
class Arc:
    other: tuple
    half: int
    center: tuple | None


@dataclass(frozen=True)
class Walk:
    other: tuple
    weight: int
    visits: int
    center: tuple | None


class ThresholdTable:
    """Cache only the required smaller ordinary arches.

    arc(y) computes Q(y), the half length of that arch, and its K-fixed
    midpoint if Q(y)=y. motion(x) replaces Q by sigma^-1 Q sigma = I.
    """

    def __init__(self):
        self.arcs = {}
        self.edges = 0

    def arc(self, y):
        if y in self.arcs:
            return self.arcs[y]
        r = position(y)
        if position(sweep(y)) > r:
            z = reflect(y)
            out = Arc(z, 1, y if y == z else None)
        else:
            x = decode(y)
            path = self.walk(x, r-1)
            z = column(path.other, r)
            if path.center is not None:
                half = r-position(x)+1+path.weight
            else:
                ticks = 2*r-position(x)-position(path.other)+2+path.weight
                assert not ticks % 2
                half = ticks//2
            out = Arc(z, half, path.center)
        self.arcs[y] = out
        self.arcs[out.other] = Arc(y, out.half, out.center)
        return out

    def motion(self, x):
        edge = self.arc(advance(x)[1])
        return Arc(retreat(edge.other), edge.half, edge.center)

    def skip(self, x, via_motion, wall):
        """Optional contraction. Return (next vertex, use I next, path data)."""
        return None

    def walk(self, start, wall):
        """Start with J until the first H>=wall or the first fixed edge.

        wall=None denotes the entire packed path. Begin with I in this
        case, since the incoming J is already fixed. Weight counts half
        the whole period when there is no wall.
        """
        x = start
        weight = visits = 0
        via_motion = wall is None
        while True:
            if via_motion:
                peak, y = advance(x)
                if wall is not None and peak >= wall:
                    return Walk(x, weight, visits, None)
            self.edges += 1
            jump = self.skip(x, via_motion, wall)
            if jump is not None:
                x, via_motion, data = jump
                weight += data.weight
                visits += data.visits
                if data.center is not None:
                    return Walk(start, weight, visits, data.center)
                continue
            if not via_motion:
                z = crossing(x)
                if x == z:
                    return Walk(start, weight, visits, crossing_center(x))
                x = z
                via_motion = True
                continue
            arc = self.arc(y)
            z = retreat(arc.other)
            width = 2+2*peak-position(x)-position(z)+2*arc.half
            hits = arc.half if peak == len(x)-1 else 0
            if x == z:
                center = motion_center(arc.center, peak, arc.half)
                return Walk(start, weight+width//2, visits+hits, center)
            weight += width
            visits += 2*hits
            x = z
            via_motion = False

    def count(self, n):
        if type(n) is not int or n < 4 or n % 2:
            raise ValueError("need an even width at least four")
        out = self.walk((n-2,)+(0,)*(n-3), None)
        period = 2*out.weight
        return {"period": period, "visits": out.visits, "epsilon": out.visits % 2,
                "pulses": period*(1+out.visits % 2)-n+1, "center": out.center}
