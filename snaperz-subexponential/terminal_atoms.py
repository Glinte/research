"""Canonical factorization of a directed second-matching edge.

A factorization records a shorter vertex and its two independent extensions.
On the left the empty extension is (). On the right None denotes an
external edge and a zero-mass parked word denotes a trivial internal lift.
"""

from dataclasses import dataclass

from reverse_erasure import dual
from snaperz import sweep
from terminal_component import Vertex
from terminal_lifts import advance, deadline, replace_tail, step
from terminal_turns import Link, Turn, rho


def missed(x, deadline):
    """Last site i absent on A^1,...,A^(deadline-i), one based, or zero."""
    if deadline < len(x):
        raise ValueError("the deadline must be at least the width")
    pending = set(range(1, len(x)+1))
    for t in range(1, deadline):
        if not pending or max(pending)+t > deadline:
            break
        x = sweep(x)
        pending = {i for i in pending if not x[i-1]}
    return max(pending, default=0)


def size(v):
    return len(v.turn.z) + len(v.turn.code) + 2 + int(v.lower)


@dataclass(frozen=True)
class Factors:
    atom: Vertex
    left: tuple
    right: tuple | None

    def expand(self):
        v = self.atom
        if self.right is not None:
            v = replace_tail(v, len(self.right)-sum(self.right), self.right)
        return Vertex(v.lower, Turn(self.left + v.turn.z, v.turn.code))

    def flip(self):
        s = step(self.atom, True)
        x = dual(advance(self.left, s.left))
        y = None if self.right is None else rho(self.right)
        return Factors(s.end, x, y)


def factor(v):
    w = v.turn
    label = w.read()
    end = v.cross(label)
    b, _ = v.weight(label)
    q = missed(w.z, deadline(v, end, b))
    c = w.code
    y = None
    if isinstance(label, Link):
        y = label.y
        c = c[:len(c)-len(y)] + (0,)*(len(y)-sum(y))
    return Factors(Vertex(v.lower, Turn(w.z[q:], c)), w.z[:q], y)


def cover(x, allowance):
    """Count x in the diagonal cover with deadline width + allowance."""
    return missed(x, len(x)+allowance) == 0
