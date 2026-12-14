"""Shortening and lifting a whole run of forward terminal returns."""

from dataclasses import dataclass

from frontier_retention import triangle, untriangle
from snaperz import sweep
from terminal_atoms import size
from terminal_component import Vertex
from terminal_lifts import advance, replace_tail
from terminal_section import shift
from terminal_turns import Link, Turn


def depth(w, label):
    """Common record levels at the two incident edges form range(depth)."""
    if not isinstance(label, Link):
        return 0
    k = len(w.code)-1-len(label.y)
    level = 0
    result = w.a
    for a in w.code[:k]:
        level += a-1
        result = min(result, level)
    return result


def f(v):
    return len(v.turn.z) + v.turn.a + 1


def remove_left(v, length):
    return Vertex(v.lower, Turn(v.turn.z[length:], v.turn.code))


def records(c):
    """Pairs (level, start) for suffixes at successive first descents."""
    if not c:
        return
    low = level = c[0]-1
    yield low, 1
    for i, a in enumerate(c[1:], 2):
        level += a-1
        if level < low:
            yield level, i
            low = level


def right_choices(v, cap, levels=None):
    """Nontrivial suffixes with given mass and depth bounds, largest first."""
    c = v.turn.code
    for h, j in records(c):
        mass = len(c)-j-h
        if mass and mass <= cap and (levels is None or h < levels):
            yield h, j


def left_choices(v, cap):
    """Nonempty balanced prefixes with the given width bound, largest first."""
    z = v.turn.z
    total = 0
    cuts = []
    for i, a in enumerate(z[:cap], 1):
        total += a
        if total == i:
            cuts.append(i)
    yield from reversed(cuts)


def pad(v, h, j):
    return Vertex(v.lower, Turn(v.turn.z, v.turn.code[:j] + (0,)*h))


def literal(x, ticks, watch=False):
    """Ordinary power, testing the terminal bit on the outputs."""
    if not watch:
        return advance(x, ticks)
    for _ in range(ticks):
        x = sweep(x)
        if x and x[-1]:
            return None
    return x


def forest(x, ticks, power):
    """Advance the Catalan factors of a parked word independently."""
    y = ()
    start = level = 0
    for j, a in enumerate(x):
        level += a-1
        if level < 0:
            if j > start:
                y += power(x[start:j], ticks, False)
            y += (0,)
            start, level = j+1, 0
    if start < len(x):
        y += power(x[start:], ticks, False)
    return y


@dataclass(frozen=True)
class Passage:
    start: Vertex
    end: Vertex
    ticks: int
    visits: int
    levels: int

    def then(self, other):
        if self.end != other.start:
            raise ValueError("disconnected passages")
        return Passage(self.start, other.end, self.ticks+other.ticks,
                       self.visits+other.visits, min(self.levels, other.levels))

    def _change(self, v, u):
        return Passage(v, u, self.ticks, self.visits, self.levels)

    def left_image(self, x, power=literal):
        if not x:
            return ()
        y = power(x, self.ticks, True)
        if y is None or literal(y, f(self.end), True) is None:
            return None
        return y

    def right_image(self, r, power=literal):
        h = len(r)-sum(r)
        if not 0 <= h < self.levels:
            raise ValueError("the suffix is not protected")
        # Work at the physical phase of this suffix at the two marks.
        a = len(self.start.turn.code)-h-1
        b = len(self.end.turn.code)-h-1
        initial = advance(triangle(r), -a)
        final = forest(initial, self.ticks, power)
        return untriangle(advance(final, b))

    def lift(self, x, r, power=literal):
        """Reapply legal removals. None means a required test failed."""
        v, u = self.start, self.end
        if r is not None:
            h = len(r)-sum(r)
            if not 0 <= h < self.levels:
                return None
            c = v.turn.code
            if (h, len(c)-h) not in records(c):
                return None
        y = self.left_image(x, power)
        if y is None:
            return None
        if r is not None:
            v = replace_tail(v, h, r)
            u = replace_tail(u, h, self.right_image(r, power))
        return self._change(Vertex(v.lower, Turn(x+v.turn.z, v.turn.code)),
                            Vertex(u.lower, Turn(y+u.turn.z, u.turn.code)))

    def reduce(self, margin=0, power=literal):
        """Remove the largest permitted prefix and record suffix independently."""
        v, u = self.start, self.end
        cap = max(0, size(v)-margin)
        x, r = (), None
        for q in left_choices(v, min(cap, len(u.turn.z))):
            candidate = v.turn.z[:q]
            y = power(candidate, self.ticks, True)
            if y is None or literal(y, f(u)-q, True) is None:
                continue
            x = candidate
            v, u = remove_left(v, q), remove_left(u, q)
            break
        for h, j in right_choices(v, cap, self.levels):
            r = v.turn.code[j:]
            v = pad(v, h, j)
            u = pad(u, h, len(u.turn.code)-len(r))
            break
        return self._change(v, u), x, r


def one(v):
    """Advance from pre(v) under A to the next mark, counting output visits."""
    y = v.turn.read()
    w = v.cross(y)
    z = w.turn.read()
    b, e = w.weight(z)
    i, j = shift(v), shift(w)
    return Passage(v, w.mirror(), b+i-j, e+i*v.lower-j*w.lower,
                   min(depth(v.turn, y), depth(w.turn, z)))
