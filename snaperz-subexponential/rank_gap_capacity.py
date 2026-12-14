"""Remove a terminal interval from a finite contact cover and recover it."""

from itertools import accumulate
from typing import NamedTuple

from local_history import inverse
from snaperz import sweep


class Code(NamedTuple):
    kind: str
    cut: int
    tick: int
    suffix: tuple
    record: tuple


def history(end, h):
    """Ordinary outputs 0 through h given the final output."""
    rows = [end]
    for _ in range(h):
        rows.append(inverse(rows[-1]))
    return tuple(reversed(rows))


def span(rows):
    active = {i for x in rows for i, a in enumerate(x) if a}
    if active != set(range(len(active))):
        raise ValueError("the occupied interval has a permanent hole")
    return len(active)


def peel(rows, threshold, paired=False):
    """Rows are consecutive, Catalan, and cover the first span(rows) sites.

    In paired mode all rows must lie in the two even sectors.
    """
    n = len(rows[-1])
    m = span(rows)
    if not n or threshold < 4:
        raise ValueError("need a nonempty cover and threshold at least four")
    d = n-m
    h = len(rows)-1
    heights = [tuple(accumulate((a-1 for a in x[:m]), initial=0)) for x in rows]
    levels = tuple(map(min, zip(*heights)))
    assert levels == tuple(sorted(levels))
    u = levels.index(d)
    batch = 2 if paired else 1
    last = next((i for i in range(m-1, u-1, -1)
                 if heights[-1][i] == d and (i+d) % batch == 0), None)
    j = last if last is not None else u+(-(u+d)) % batch
    if m-j >= threshold:
        # A visit of odd prefix mass on the final row can lie one
        # site after the last visit of even prefix mass.
        if paired:
            j += 2
        # A marker moves left exactly when the preceding surplus
        # on the following output equals the same minimum.
        t = next(t for t, a in enumerate(heights) if a[m-1] == d)
        i = m-1
        moves = []
        while i > j:
            t += 1
            assert heights[t][i-1] in (d, d+1)
            moves.append(int(heights[t][i-1] == d))
            i -= moves[-1]
            assert heights[t][i] == d
        assert moves[-1] == 1
        if paired:
            assert moves[0] == 1
            assert moves[1::2] == moves[2::2]
        code = Code("cross", j, t, (1,), tuple(reversed(moves)))
    elif last is not None:
        t = h
        code = Code("short", j, t, rows[t][j:m], ())
    else:
        j = u-1
        assert j >= 0
        t = next(t for t, a in enumerate(heights) if a[j] == levels[j])
        if paired and (j+levels[j]) % 2:
            j -= 1
        assert 0 <= heights[t][j] < d
        code = Code("drop", j, t, rows[t][j:m], ())
    # Pad the isolated prefix to its mass and retime it to the old end.
    prefix = rows[t][:j]+(0,)*heights[t][j]
    for _ in range(h-t):
        prefix = sweep(prefix)
    return prefix, code


def restore(prefix, code, h):
    """Recover the last row of the old interval from the shorter one."""
    _, j, t, suffix, record = code
    for _ in range(h-t):
        prefix = inverse(prefix)
    assert not any(prefix[j:])
    x = prefix[:j]
    for grow in record:
        if grow:
            x += (1,)
        else:
            assert x[-1] == 0
        x = inverse(x)
        t -= 1
    x += suffix
    x += (0,)*(sum(x)-len(x))
    for _ in range(h-t):
        x = sweep(x)
    return x
