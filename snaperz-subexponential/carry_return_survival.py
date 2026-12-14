"""Bound the spacing of queue labels surviving both sides of a doubling."""

from itertools import product

from clock_lift_doublings import prime
from height_rows import local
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


def ancestors(first):
    """Possible ancestors of cut 10 between A and B in the 17-site test."""
    a = (first, 3, 2, 1, 0, 5, 4, 3, 2, 1, 0, 1, 0, 3, 2, 1, 0)
    cuts = {10}
    for _ in range(10):
        yield tuple(sorted(cuts))
        b = local(a)
        if not cuts or not 0 < min(cuts) or max(cuts) >= len(b):
            raise ArithmeticError("insufficient window for the tested cuts")
        cuts = ({i-1 for i in cuts if a[i-1] == 1}
                | {i for i in cuts if b[i] == 0})
        a = b
    yield tuple(sorted(cuts))


def survive(queues, first, pairs):
    """Number of paired drives keeping every queue alive at each prefix."""
    counts = [0]*(pairs+1)

    def visit(row, depth):
        counts[depth] += 1
        if depth == pairs:
            return
        for bit in (0, 1) if depth else (first,):
            next_row = []
            for q in row:
                out, y = step(q, bit)
                other, z = step(y, bit)
                if out != other:
                    raise ArithmeticError("unpaired output")
                if not z:
                    break
                next_row.append(z)
                bit = out
            else:
                visit(next_row, depth+1)

    visit(queues, 0)
    return tuple(counts)


def six_runs():
    """Three forbidden runs, sampled through the first failing pair."""
    a, b = prime(3), prime(1)+prime(2)
    return (survive((a,)*5, 0, 14), survive((b,)*8, 1, 17),
            survive((b, a, a), 1, 5))


if __name__ == "__main__":
    for m, (count, maximum) in enumerate(certificate(), 1):
        print(2*m, count, maximum)
    for first in (0, 4):
        print(first, tuple(ancestors(first)))
    for counts in six_runs():
        print(len(counts)-1, sum(counts), counts[-1])
