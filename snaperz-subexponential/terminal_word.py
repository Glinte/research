"""Independent left and right tests for an arbitrary word of N atoms."""

from dataclasses import dataclass

from frontier_retention import triangle, untriangle
from snaperz import sweep
from terminal_atoms import Factors, factor, size
from terminal_component import Vertex
from terminal_passage import f, literal, one
from terminal_turns import Link


def parked(word):
    h = 0
    for a in reversed(word):
        h += 1-a
        if a < 0 or h < 0:
            return False
    return True


@dataclass(frozen=True)
class Front:
    lower: bool
    head: int
    digits: tuple
    deficit: int | None

    def accepts(self, y):
        if self.deficit is None:
            return not y
        return parked(y) and len(y)-sum(y) == self.deficit


def front(v):
    """The copy bit and used digits of any turn, with the unused deficit."""
    link = v.turn.read()
    c = v.turn.code
    if isinstance(link, Link):
        used = len(c)-len(link.y)
        return Front(v.lower, v.turn.a, c[1:used], len(link.y)-sum(link.y))
    return Front(v.lower, v.turn.a, c[1:], None)


def transfer(y, outgoing, incoming):
    """From K Y to K Y' using forward sweeps only. None on failure."""
    if (outgoing.lower, outgoing.head) != (incoming.lower, incoming.head):
        return None
    for b in reversed(outgoing.digits):
        y = (0,)+y
        for _ in range(b):
            y = sweep((y[0]+1,)+y[1:])
        y = sweep(y)
    for c in incoming.digits:
        if not y or y[0] != c:
            return None
        y = sweep(y[1:])
    return y if incoming.accepts(y) else None


@dataclass(frozen=True)
class Letter:
    atom: Vertex
    start: Front
    flipped: Front
    after: tuple
    ticks: int
    visits: int
    deadline: int


def letter(v):
    if factor(v).atom != v:
        raise ValueError("the vertex must be irreducible")
    arc = one(v)
    return Letter(v, front(v), front(arc.end.mirror()), arc.end.turn.z,
                  arc.ticks, arc.visits, arc.ticks+f(arc.end))


class Word:
    def __init__(self, atoms):
        cache = {}
        self.letters = []
        for a in atoms:
            if a not in cache:
                cache[a] = letter(a)
            self.letters.append(cache[a])
        if not self.letters:
            raise ValueError("at least one atom required")
        self.first = self.letters[0]
        self.width = size(self.first.atom)

    def transitions(self):
        return zip(self.letters, self.letters[1:])

    def left(self, x):
        """Check X independently. Return its value at the last atom."""
        if not parked(x) or sum(x) != len(x):
            return None
        for a, b in self.transitions():
            y = literal(x, a.ticks, True)
            if y is None or literal(y, a.deadline-a.ticks, True) is None:
                return None
            z = b.atom.turn.z
            whole = y+a.after
            if len(whole) < len(z) or whole[len(whole)-len(z):] != z:
                return None
            x = whole[:len(whole)-len(z)]
        if literal(x, self.letters[-1].deadline, True) is None:
            return None
        return x

    def right(self, y):
        """Check raw K Y independently. Return its value at the last atom."""
        if not self.first.start.accepts(y):
            return None
        for a, b in self.transitions():
            y = transfer(y, a.flipped, b.start)
            if y is None:
                return None
        return y

    def start(self, x, y):
        """Expand the accepted initial factors to the unique full vertex."""
        if self.left(x) is None or self.right(y) is None:
            return None
        r = None if self.first.start.deficit is None else untriangle(y)
        return Factors(self.first.atom, x, r).expand()

    def left_window(self):
        """Advance the free X by H. The last L sites then suffice."""
        offset = time = loss = horizon = 0
        for a, b in self.transitions():
            horizon = max(horizon, time+a.deadline)
            time += a.ticks
            offset += len(a.after)-len(b.atom.turn.z)
            loss = max(loss, -offset-time)
        horizon = max(horizon, time+self.letters[-1].deadline)
        return horizon, loss+horizon

    def right_window(self):
        """Only these first particle ranks of K Y can affect the tests."""
        return sum(len(a.flipped.digits)+len(b.start.digits)+sum(b.start.digits)
                   for a, b in self.transitions())


def itinerary(v, length):
    """Literal unlocated atom word and its initial exterior factors."""
    start = factor(v)
    atoms = []
    for _ in range(length):
        atoms.append(factor(v).atom)
        v = one(v).end
    return tuple(atoms), start.left, triangle(start.right or ())
