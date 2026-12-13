"""Literal comparisons of marked site blocks and rank contact endpoints."""

from bisect import bisect_left

from mass_kernel_blocks import blocks
from peak_gap_code import decode
from rank_release_images import Lap
from snaperz import sweep


def charges(n):
    """Assign each distinct charged block to a first rank cover endpoint."""
    lap = Lap(n)
    rows = lap.rows+[lap.rows[0]]
    seen = set()
    for block in blocks(n):
        if block.digits in seen:
            continue
        seen.add(block.digits)
        start = len(lap.masks)+block.phase
        arrival = start+1+len(block.digits)+sum(block.digits)
        a = bisect_left(rows[start], block.left)
        b = a+sum(block.state)
        mask = 0
        for t in range(start, arrival):
            mask |= lap.masks[t]
        assert not mask & (1 << a)
        assert all(mask & (1 << i) for i in range(a+1, b))
        while b < n and mask & (1 << b):
            b += 1
        pending = (1 << b)-(1 << (a+1))
        for t in range(start, arrival):
            pending &= ~lap.masks[t]
            if not pending:
                y = rows[t+1][a:b]
                yield block, tuple(v-y[0] for v in y)
                break
        else:
            raise AssertionError("marker arrived before a required contact")


def prefix(digits):
    return decode((1,)+sum(((0,)*v+(1,) for v in digits), ()))


def sample_rows(n, table):
    """A sufficient set of occupancy rows from a completed DebitWall table.

    The proof only needs the size of the set. This literal check decodes unary
    strings and sweeps to the first injection, so it can take a long time.
    """
    yield (n,)
    for (m, digits), path in table.single.items():
        p = prefix(digits)
        row = p+(m-sum(p),)
        yield row
        row = sweep(row)
        yield row
        for _ in range(path.ticks-path.positive-1):
            row = sweep(row)
        for _ in range(m-path.end.birth[-1]+1):
            yield row[:-1]+(n-sum(row[:-1]),)
            row = sweep(row)
        p = prefix(path.end.digits)
        yield p+(n-sum(p),)
    for digits, paths in table.powers.items():
        yield prefix(digits)+(1,)
        p = prefix(paths[0].end.digits)
        yield p+(n-sum(p),)
