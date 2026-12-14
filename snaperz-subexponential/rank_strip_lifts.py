"""Audit increasing-width lifts on a short collection of supplied packed laps."""

from collections import defaultdict
from itertools import pairwise
from math import comb

from rank_cover import contacts, step
from rank_gap_root import Event, graph
from rank_gap_word import first, marks, previous


def lift(x, row):
    """Recover a specified ancestor from the projected row at x's tick."""
    assert row[:len(x.row)] == x.row
    while len(x.row) < len(row):
        a = len(x.row)
        seen = 0
        old = row
        while not (contacts(old) >> a & 1):
            seen |= contacts(old)
            old = previous(old)
        while True:
            row = step(row)
            seen |= contacts(row)
            if seen >> a & 1:
                break
        x = Event(a, first(row, seen))
        assert len(x.row) > a
    return x


def pooled(limit):
    child = {}
    birth = {}
    source = {}
    fan = defaultdict(set)
    packed = set()
    for n in range(2, limit + 1):
        g, hits = graph(n)
        period = sum(v for x, v in hits.items() if x.cut == 1)
        rows = [(0,) * n]
        for _ in range(period):
            rows.append(step(rows[-1]))
        assert rows[-1] == rows[0]
        for t, events in enumerate(marks(rows[1:]), 1):
            for cut, (_, row) in events.items():
                v = Event(cut, row)
                if v in g and v not in birth:
                    assert row not in packed
                    birth[v] = n
                    source[v] = (rows, t)
        packed.update(rows)
        for v, kids in g.items():
            assert v in source
            if kids:
                x = min(kids)
                assert child.setdefault(v, x) == x
                q = v.row[v.cut] + 1
                fan[x, q].add(v)
    return birth, child, source, max(map(len, fan.values()), default=1)


def segments(v, child, d):
    """Downward steps as (lower type, immediate parent, upper type)."""
    while v in child:
        y = v
        while y in child and len(child[y].row) > len(v.row) - d:
            y = child[y]
        if y not in child:
            return
        x = child[y]
        yield x, y, v
        v = x


def trace(segment, child, source):
    x, y, v = segment
    rows, t = source[v]
    b = len(v.row)
    u = v
    while True:
        a = u.cut
        s = t - 1
        while rows[s][a] - rows[s][a - 1] > 1:
            s -= 1
        z = child[u]
        tick, = (i for i in range(s + 1, t) if rows[i][:a] == z.row)
        if z == x:
            break
        u = z
        t = tick
    assert u == y
    assert lift(x, rows[tick][:b]) == v
    left = tuple(r[:a] for r in rows[s + 1:t])
    right = tuple(r[a:b] for r in rows[s + 1:t])
    assert right and all(r[0] == y.row[a] + 1 for r in right)
    return left, right


def audit(limit, d):
    if limit < 2 or d < 1:
        raise ValueError("use at least two particles and a positive width step")
    birth, child, source, bound = pooled(limit)
    options = defaultdict(dict)
    histories = {}
    for top in birth:
        intervals = []
        for x, y, v in segments(top, child, d):
            left, right = trace((x, y, v), child, source)
            q = y.row[y.cut] + 1
            assert histories.setdefault((x, q), left) == left
            span = max(r[-1] for r in right) - q + 1
            key = x, q, len(v.row), birth[v], span
            options[key][v] = right
            intervals.append((q, q + span))
            assert birth[x] <= birth[y] <= birth[v]
        assert all(high <= low for (low, _), (_, high) in pairwise(intervals))

    for (x, _, b, _, span), alternatives in options.items():
        k = b - len(x.row)
        assert k >= d
        assert len(alternatives) <= comb(k + span - 1, k)
        assert len(alternatives) <= bound * comb(d + span, d)
        for offset in zip(*alternatives.values(), strict=True):
            assert len(set(offset)) == len(offset)
    return (len(birth), len(birth) - len(child), bound,
            max(map(len, options.values()), default=1))


if __name__ == "__main__":
    import sys

    print("V L A max_F")
    print(*audit(int(sys.argv[1]), int(sys.argv[2])))
