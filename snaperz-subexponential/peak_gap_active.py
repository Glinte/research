"""A finite test for marker code classes closed under positive appends."""

from dataclasses import dataclass
from itertools import product

from peak_gap_code import decode, descend, encode
from snaperz import sweep


@dataclass(frozen=True)
class Edge:
    prefix: tuple
    delay: int
    pushes: tuple


def active(u, a):
    """From a pull of a positive pile, find the next such pull at this cut."""
    v, drop = descend(u)
    if not drop or type(a) is not int or a < 1:
        raise ValueError("the cut must pull a positive pile")
    y = v + (a+1,)
    pushes = []
    tick = 1
    while True:
        z = sweep(y)
        if z[-1] == 1 and pushes:
            return Edge(y, tick, tuple(pushes))
        if z[-1] >= 2:
            pushes.append(tick)
            z = z[:-1] + (z[-1]-1,)
        y = z
        tick += 1


def certificate(u):
    """Tabulate through the eventual affine regime. Return None if unbounded."""
    code = encode(u)
    if code is None or not code or not code[-1]:
        raise ValueError("an admissible prefix ending in a drop is required")
    top = len(code)+len(u)+1
    rows = tuple(active(u, a) for a in range(1, top+2))
    if rows[-1].prefix != rows[-2].prefix:
        return None
    return rows[:-1]


def closed(words):
    """Test a finite set of active prefixes at one fixed cut."""
    words = frozenset(words)
    if len({len(w) for w in words}) > 1:
        raise ValueError("one cut required")
    for u in words:
        rows = certificate(u)
        if rows is None or any(row.prefix not in words for row in rows):
            return False
    return True


def fixed_counts(t):
    """Singleton closed sets by normalized marker code length."""
    out = []
    for n in range(1, t+1):
        count = 0
        for middle in product((0, 1), repeat=max(0, n-2)):
            u = decode((1,)+middle+(1,)*(n > 1))
            if active(u, 1).prefix == u and closed((u,)):
                count += 1
        out.append(count)
    return out


if __name__ == "__main__":
    print(fixed_counts(12))
