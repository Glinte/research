"""Passage reduction at every site silent on the physical outputs."""

from dataclasses import dataclass

from frontier_retention import triangle, untriangle
from snaperz import sweep
from terminal_atoms import size
from terminal_component import Vertex
from terminal_passage import f, forest, left_choices, literal, one, remove_left
from terminal_table import Table, row
from terminal_turns import Turn


class Support:
    def __init__(self):
        self.mask = 0

    def row(self, x):
        self.mask |= sum(1 << i for i, a in enumerate(x) if a)

    def passage(self, p):
        self.mask |= p.sites


def direct(x, ticks, watch, observe):
    for _ in range(ticks):
        x = sweep(x)
        observe.row(x)
        if watch and x and x[-1]:
            return None
    return x


def tail(v):
    return triangle(v.turn.code[1:])


def right(v, q, y):
    """Keep the first q sites, insert y before the outer zero and copy bit."""
    z = v.turn.z
    j = q-len(z)-2
    if j < 0 or not v.turn.a:
        raise ValueError("cut before the inner word")
    return Vertex(v.lower, Turn(z, (v.turn.a,)+untriangle(tail(v)[:j]+y)))


def cuts(v, cap):
    """All positive-mass raw suffixes at or below the cap, longest first."""
    yield from suffixes(len(v.turn.z)+2, tail(v), cap)


def suffixes(first, y, cap):
    mass = sum(y)
    for i, a in enumerate(y):
        if not mass:
            break
        if mass <= cap:
            yield first+i, len(y)-i-mass, y[i:]
        mass -= a


def join(v, x):
    return Vertex(v.lower, Turn(x+v.turn.z, v.turn.code))


def mask(q, lower, h, start, inside=0):
    """Keep q low bits, replace h sites, set the outer zero and copy bit."""
    base = start & ((1 << q)-1)
    return base | (inside << q) | (int(lower) << (q+h+1))


@dataclass(frozen=True)
class Barrier:
    start: Vertex
    end: Vertex
    ticks: int
    visits: int
    sites: int

    def then(self, other):
        if self.end != other.start:
            raise ValueError("disconnected passages")
        return Barrier(self.start, other.end, self.ticks+other.ticks,
                       self.visits+other.visits, self.sites | other.sites)

    def silent(self, q):
        return not self.sites & (1 << (q-1))

    def reduce(self, margin=0, power=None):
        """Neither side needs a recursive power when the support is known."""
        v, u, bits = self.start, self.end, self.sites
        cap = max(0, size(v)-margin)
        x, r = (), None
        for q, h, y in cuts(v, cap):
            if self.silent(q):
                r = y
                bits = mask(q, v.lower, h, bits)
                v = right(v, q, (0,)*h)
                u = right(u, q, (0,)*h)
                break
        for q in left_choices(v, min(cap, len(u.turn.z))):
            if not self.silent(q):
                continue
            if literal(u.turn.z[:q], f(u)-q, True) is None:
                continue
            x = v.turn.z[:q]
            bits >>= q
            v, u = remove_left(v, q), remove_left(u, q)
            break
        return Barrier(v, u, self.ticks, self.visits, bits), x, r

    def lift(self, x, r, power=direct):
        """Test the barrier in the short word before any recursive calls."""
        v, u, bits = self.start, self.end, self.sites
        if r is not None:
            h = len(r)-sum(r)
            q = size(v)-int(v.lower)-1-h
            if (h < 0 or q < len(v.turn.z)+2 or not self.silent(q)
                    or (h and any(tail(v)[-h:]))):
                return None
        left = Support()
        y = ()
        if x:
            y = power(x, self.ticks, True, left)
            if y is None or literal(y, f(u), True) is None:
                return None
        if r is not None:
            inside = 0
            offset = 0

            def component(z, ticks, watch):
                nonlocal inside, offset
                # A nonempty Catalan factor starts at the next nonzero.
                while not r[offset]:
                    offset += 1
                seen = Support()
                value = power(z, ticks, watch, seen)
                inside |= seen.mask << offset
                offset += len(z)
                return value

            end = forest(r, self.ticks, component)
            bits = mask(q, v.lower, len(r), bits, inside)
            v, u = right(v, q, r), right(u, q, end)
        return Barrier(join(v, x), join(u, y), self.ticks, self.visits,
                       bits << len(x) | left.mask)


def observed(v):
    p = one(v)
    seen = Support()
    direct(row(v), p.ticks, False, seen)
    return Barrier(v, p.end, p.ticks, p.visits, seen.mask)


class BarrierTable(Table):
    _one = staticmethod(observed)

    @staticmethod
    def _key(v):
        # Index by raw V. This changes neither z nor any left test.
        return Vertex(v.lower, Turn(v.turn.z, v.turn.code[:1]+tail(v)))

    @staticmethod
    def _rights(key, cap):
        # Avoid undoing K separately at every possible cut.
        z, code = key.turn.z, key.turn.code
        for i, h, r in suffixes(1, code[1:], cap):
            yield Vertex(key.lower, Turn(z, code[:i]+(0,)*h)), r
