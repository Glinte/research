"""An O(n)-gap section for every ordinary orbit, with the original tick clock."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan
from frontier_retention import untriangle
from prime_slices import unpack
from snaperz import sweep
from terminal_component import Vertex
from terminal_turns import Turn


def phase(v):
    """Ordinary row marking the start of v's interval in inverse time."""
    return v.mirror().turn.state + (1,)*v.lower


def marker(x):
    """Recognize a section row and recover its vertex, or return None."""
    if len(x) < 2:
        return None
    lower = bool(x[-1])
    y = x[:-1] if lower else x
    if y[-1]:
        return None
    z, inner = unpack(y)
    moved = inverse_sweep(inner)
    if moved[0] != 1:
        return None
    c = untriangle(moved[1:])
    w = Turn(z, c)
    for _ in range(w.a+1):
        z = sweep(z)
        if z and z[-1]:
            return None
    return Vertex(lower, w.reflect())


def shift(v):
    return len(v.turn.code) - int(v.lower)


@dataclass(frozen=True)
class Arc:
    start: Vertex
    end: Vertex
    ticks: int
    visits: int

    def ones(self, t):
        """Number of terminal ones in the first t inputs of this interval."""
        if not 0 <= t <= self.ticks:
            raise ValueError("outside the interval")
        if self.start.lower:
            return min(t, self.visits)
        w = self.start.turn
        first = 2*len(w.code) + 1 - w.a
        return min(self.visits, max(0, t-first))


def interval(v):
    """First return of phase(v) to the section under inverse sweep."""
    label = v.turn.read()
    end = v.cross(label).mirror()
    b, e = v.weight(label)
    i, j = shift(v), shift(end)
    return Arc(v, end, b+j-i, e+j*end.lower-i*v.lower)


def locate(x):
    """Return (interval, offset) for an arbitrary Catalan row of width >= 2."""
    x = catalan(x)
    if len(x) < 2:
        raise ValueError("width at least two required")
    for t in range(3*len(x)-4):
        v = marker(x)
        if v is not None:
            return interval(v), t
        x = sweep(x)
    raise AssertionError("section gap bound exceeded")
