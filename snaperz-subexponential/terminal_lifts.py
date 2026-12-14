"""Independent extensions of short terminal moves, on either side."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from frontier_retention import triangle, untriangle
from reverse_erasure import dual
from snaperz import sweep
from terminal_component import Vertex
from terminal_turns import Link, Turn, rho


def advance(x, t):
    step = sweep if t >= 0 else inverse_sweep
    for _ in range(abs(t)):
        x = step(x)
    return x


def tail_shift(x, t):
    """G_t = U A^t K."""
    return untriangle(advance(triangle(x), t))


@dataclass(frozen=True)
class Scan:
    image: tuple
    steps: int
    hit: int | None

    def witness(self):
        """A Catalan counterexample to independent extension on the right."""
        if self.hit is None:
            raise ValueError("the factorization holds with every suffix")
        n = self.steps - self.hit + 1
        root = (n,) + (0,)*(n-1)
        return rho(tail_shift(root, 1-self.hit))


def scan(word):
    """Calculate rho using only forward sweeps. Record the first active cut."""
    x = ()
    steps = 0
    hit = None

    def tick(y):
        nonlocal steps, hit
        steps += 1
        y = sweep(y)
        if hit is None and y and y[-1]:
            hit = steps
        return y

    for a in reversed(word):
        x = (0,) + x
        for _ in range(a):
            x = tick((x[0]+1,) + x[1:])
        x = tick(x)
    z = []
    while x:
        z.append(x[0])
        x = tick(x[1:])
    return Scan(tuple(z), steps, hit)


@dataclass(frozen=True)
class Step:
    """An edge at a short turn and its left and right extension parameters."""
    start: Vertex
    end: Vertex
    cross: bool
    weight: tuple
    left: int
    tail: tuple | None

    def prepend(self, prefix):
        """Apply the edge with a Catalan prefix. None if the test fails."""
        x = prefix
        for _ in range(self.left):
            x = sweep(x)
            if x and x[-1]:
                return None
        w = self.end.turn
        return Vertex(self.end.lower, Turn(dual(x) + w.z, w.code))

    def append(self, suffix):
        """Replace an equal-deficit zero tail by suffix, if the test allows."""
        if self.tail is None or scan(self.tail).hit is not None:
            return None
        deficit = len(suffix) - sum(suffix)
        y = tail_shift(rho(suffix), 2*len(self.tail) + sum(self.tail))
        return replace_tail(self.end, deficit, y)


def replace_tail(v, deficit, suffix):
    """Extend a turn after dropping the spare zeros at its right end."""
    c = v.turn.code
    if deficit < 0 or deficit != len(suffix)-sum(suffix):
        raise ValueError("incorrect deficit")
    if len(c) <= deficit or c[len(c)-deficit:] != (0,)*deficit:
        raise ValueError("a nonempty code with sufficient trailing zeros is required")
    return Vertex(v.lower, Turn(v.turn.z, c[:len(c)-deficit] + suffix))


def deadline(v, other, ticks):
    """Left extension horizon at the second matching, in either direction."""
    w = v.turn
    shift = len(other.turn.code) - int(other.lower) - len(w.code) + int(v.lower)
    return len(w.z) + w.a + 1 + ticks + shift


def step(v, cross, deficit=0):
    """Parameters for adjoining a left prefix or replacing deficit spare zeros."""
    w = v.turn
    c = w.code
    label = w.read()
    end = v.cross(label) if cross else v.mirror()
    p, e = v.weight(label)
    left = deadline(v, end, p) if cross else len(w.z) + w.a + 1
    tail = None
    if c and (not cross or isinstance(label, Link)):
        y = label.y if cross else c[1:]
        if 0 <= deficit <= len(y) and y[len(y)-deficit:] == (0,)*deficit:
            tail = y[:len(y)-deficit]
    return Step(v, end, cross, (p, e), left, tail)
