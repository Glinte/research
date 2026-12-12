"""Alternate two reflected first returns at any internal even rank."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word as dual
from cut_time_releases import Release, Table, _last
from frontier_retention import drain_code, triangle, untriangle
from local_score_obstruction import sector
from mass_prefix import project
from reflection_bridge import contact_reflection_diagonal as reflect
from sixteen_section import is_catalan
from snaperz import sweep


@dataclass(frozen=True)
class Boundary:
    """Mass-m projection, excess in its last pile, and the remaining suffix."""

    left: tuple
    excess: int
    right: tuple

    def row(self):
        r = _last(self.left)
        return self.left[:r] + (self.left[r]+self.excess,) + self.right

    def reversed(self):
        """Reflection at the mass cut, valid before or after a J pair."""
        b, *z = dual((self.excess+1,) + self.right)
        return Boundary(reflect(self.left), b-1, tuple(z))

    def crossed(self):
        """J on post-pair boundaries, evaluated by independent reflections."""
        m = len(self.left)
        r = _last(self.left)
        x = list(reflect(project(self.left, m-2)) if m > 2 else ()) + [0, 0]
        x[r] += 2
        a, *c = drain_code(self.right)
        tail = untriangle(sweep(dual(triangle(c))))
        z = dual(triangle((self.excess+2,) + tail))
        return Boundary(tuple(x), a-2, z)

    def correction(self):
        """Sum of terminal observations at the k-1 strictly preceding times."""
        x = self.row()
        answer = 0
        for _ in range(len(x)-len(self.left)-1):
            x = inverse_sweep(x)
            answer += x[-1]
        return answer

    @classmethod
    def read(cls, state, rank):
        """Return None outside the post-pair section."""
        x = tuple(state)
        if not is_catalan(x) or sector(x) not in (0, 1):
            raise ValueError("need a Catalan source in an alternating even sector")
        if type(rank) is not int or rank % 2 or not 0 < rank < len(x):
            raise ValueError("expected a proper even rank")
        y = project(x, rank)
        r = _last(y)
        e = x[r] - y[r]
        if not e % 2 and y[r] >= 2 and x[r+1]:
            return cls(y, e, x[r+1:])
        return None


@dataclass(frozen=True)
class Edge:
    other: Boundary
    duration: int
    visits: int


def crossing(x):
    """J = two suppressed advances after reflection."""
    v = x.reversed().row()
    return Edge(x.crossed(), 2, v[-1] + sweep(v)[-1])


def motion(x, table):
    """I = move to the next pair and reflect, allowing a zero duration."""
    y, e, z = x.left, x.excess, x.right
    ticks = visits = 0
    if not e:
        y, z, e, a, slots, visits = table.deposit(Release(y, z))
        ticks = a + 2*slots.length
    while True:
        v = sweep(y)
        if _last(v) > _last(y):
            break
        assert _last(v) == _last(y)-1
        visits += z[-1]
        ticks += 1
        y, z = v, (0,) + sweep(z)
    return Edge(Boundary(y, e, z).reversed(), ticks, visits)


def count(width, rank):
    """Half-lap count with exact visits and a single end correction."""
    y = Release.root(width, rank).left
    k = width-rank
    t = 2*((k+2)//4)
    x = Boundary(y, k-t, (1,)*t + (0,)*(width-1-t))
    table = Table()
    ticks = hits = edges = 0
    via_crossing = k % 4 == 2
    while True:
        out = crossing(x) if via_crossing else motion(x, table)
        fixed = out.other == x
        ticks += out.duration * (1 if fixed else 2)
        hits += out.visits * (1 if fixed else 2)
        if fixed and edges:
            hits -= x.correction()
            return {"period": ticks, "epsilon": hits % 2, "visits": hits,
                    "pulses": (1 + hits % 2)*ticks - width + 1,
                    "edges": edges+1, "end": x, "crossing": via_crossing}
        assert fixed or edges
        x = out.other
        via_crossing = not via_crossing
        edges += 1
