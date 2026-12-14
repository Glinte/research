"""A seven-site device with a rigid input and two different path endings."""

from itertools import pairwise

START = (0, 0, 0, 0, 3, 3, 0)
RESET = (0, 0, 0, 0, 1, 1, 0)
PRE = ((4, 4, 0), (6, 6, 0), (6, 2, 0), (4, 4, 15), (8, 2, 129), (4, 6, 8), (8, 2, 14))
POST = ((4, 4, 6), (6, 8, 30), (6, 2, 31), (4, 4, 9), (10, 2, 640))
IDLE = ((4, 2, 0),)


def pulse(bit):
    """Triples of hole spacing, positive input current and big-endian right mask."""
    return (
        (4, 6, 7),
        (8, 6, 158),
        (6, 4, 30),
        (6, 8, 30),
        (6, 4, 25),
        (8, 4 + 2 * bit, 159),
        (8, 2, 159),
        (4, 6 - 2 * bit, 9),
        (10, 2, 926),
        (4, 2, 6),
        (4, 2, 6),
    )


def run(program, start=START):
    """Check one loop and return the eight relative prefix masses per tick."""
    x = start
    left = 0
    rows = []
    for gap, amount, mask in program:
        for d in range(gap):
            assert bool(x[0]) == bool(d)
            f = amount if not d else 0 if d == 1 else -1
            right = mask >> (gap - 1 - d) & 1
            assert not right or x[-1]
            flow = [f] + [v * (not w) - bool(v) for v, w in pairwise(x)]
            flow.append(-1 if right else max(0, x[-1] - 1))
            rows.append(tuple(left + sum(x[:j]) for j in range(8)))
            x = tuple(v + a - b for v, a, b in zip(x, flow, flow[1:]))
            left -= f
    assert x == start and left == 0
    return rows


def reflect(rows):
    """Dual relative prefix masses on the periodic strip."""
    period = len(rows)

    def dual(u, j):
        t = -u + min(row[j] for row in rows)
        while t + 1 - rows[(t + 1) % period][j] <= -u:
            t += 1
        return t + u

    return [tuple(dual(u, j) for j in range(8)) for u in range(period)]


def piles(row):
    return tuple(b - a for a, b in pairwise(row))


def dual_pair(bit):
    """Return one padded loop and its reflected partner at the same reset."""
    rows = run(IDLE * 12 + PRE + pulse(bit) + POST + IDLE * 12, RESET)
    return rows, reflect(rows)
