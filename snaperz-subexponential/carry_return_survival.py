"""Bound the spacing of queue labels surviving both sides of a doubling."""

from itertools import product

from clock_lift_doublings import prime
from queue_cycles import step


def shallow(m):
    """All concatenations of even shallow primes of total width 2m."""
    if not m:
        yield ()
    for k in range(1, m+1):
        for suffix in shallow(m-k):
            yield prime(k)+suffix


def score(a, b):
    """Potential at a cut, with the first drive ordered before its opposite."""
    return (int(any(a) and any(b[1:]))
            + int(a == (0, 0, 0, 1) and b == (1, 0, 0, 1)))


def transmit(q, a):
    """Send one bit per pair. Return None if the queue dies."""
    out = []
    for bit in a:
        b, q = step(q, bit)
        c, q = step(q, bit)
        if b != c:
            raise ArithmeticError("outputs are not paired")
        out.append(b)
    return tuple(out) if q else None


def increments(m):
    """All potential increments over one surviving width-2m interval."""
    for q in shallow(m):
        for bits in product((0, 1), repeat=5):
            a, b = (0, 0)+bits[:2], (1,)+bits[2:]
            u, v = transmit(q, a), transmit(q, b)
            if u is None or v is None:
                continue
            if u[0]:
                u, v = v, u
            if u[0] or not v[0]:
                raise ArithmeticError("opposite first bits required")
            if not u[1]:
                yield score(u, v)-score(a, b)


def certificate():
    """Counts and maxima for all cases below the trivial potential bound."""
    rows = []
    for m in range(1, 6):
        values = list(increments(m))
        rows.append((len(values), max(values, default=None)))
    return tuple(rows)


if __name__ == "__main__":
    for m, (count, maximum) in enumerate(certificate(), 1):
        print(2*m, count, maximum)
