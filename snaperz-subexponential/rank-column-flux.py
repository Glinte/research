"""Read common surplus words independently from the two incident fluxes."""

from collections import Counter

from snaperz import states, sweep


def lap(x):
    rows = [x]
    y = sweep(x)
    while y != x:
        rows.append(y)
        y = sweep(y)
    return rows[:1] + rows[:0:-1]


def flux(rows, i):
    level = [sum(x[:i])-i for x in rows]
    return [a-b for a, b in zip(level, level[1:]+level[:1])]


def blocks(values):
    start = None
    for i, x in enumerate(values + [0]):
        if x and start is None:
            start = i
        if not x and start is not None:
            yield start, i
            start = None


def incoming(f):
    """Begin on an empty tick."""
    support = [False]
    for x, y in zip(f, f[1:]+f[:1]):
        if x < 0:
            assert support[-1]
            support.append(y < 0)
        else:
            support.append(x > 0 or support[-1])
    assert not support.pop()
    for g, stop in blocks(support):
        h = f[g-1]
        b = f[g:stop].count(-1)
        yield g, stop, b-h, h == b == 1


def outgoing(z):
    for g, stop in blocks(z):
        yield g, stop+(z[stop-1] < 0), -sum(z[g:stop])


def common(initial, length, records):
    before = after = initial
    words = []
    for g, stop, delta in records:
        assert len(words) < g
        words.extend([(after, after)]*(g-len(words)))
        before, after = after, after+delta
        words.extend([(before, after)]*(stop-g))
    assert after == initial
    words.extend([(after, after)]*(length-len(words)))
    return words


def check(rows, totals, even_sector=False):
    n = len(rows[0])
    totals["cycles"] += 1
    for j in range(1, n):
        # A permanently occupied site of a general cycle has no complete run.
        t = next((i for i, row in enumerate(rows) if not row[j]), None)
        if t is None:
            continue
        order = rows[t:] + rows[:t]
        f, z = flux(order, j), flux(order, j+1)
        data = list(incoming(f))
        right = list(outgoing(z))
        support = [row[j] > 0 for row in order]
        assert [(g, s) for g, s, _, _ in data] == list(blocks(support))
        visible = []
        d = [sum(row[:j])-j for row in order]
        expected = list(zip(d, d))
        for g, stop, delta, unit in data:
            before, after = d[g-1], d[stop % len(rows)]
            assert delta == after-before
            expected[g:stop] = [(before, after)]*(stop-g)
            totals["episodes"] += 1
            totals["changing"] += delta != 0
            if any(z[g:stop]):
                visible.append((g, stop, delta))
                totals["visible units"] += unit
                assert not (even_sector and unit)
            else:
                totals["invisible"] += 1
                assert unit and (not even_sector or stop == g+1)
        assert right == visible
        left = [record[:3] for record in data]
        assert common(d[0], len(rows), left) == expected
        assert common(d[0], len(rows), right) == expected


if __name__ == "__main__":
    small = Counter()
    for width in range(1, 11):
        seen = set()
        for state in states(width):
            if state not in seen:
                cycle = lap(state)
                seen.update(cycle)
                check(cycle, small)
    print("All cycles through 10", dict(small))
    packed = [Counter(), Counter()]
    for width in range(1, 31):
        check(lap((width,)+(0,)*(width-1)), packed[width % 2], width % 2 == 0)
    for parity, counts in zip(("even", "odd"), packed):
        print("Packed", parity, "through 30", dict(counts))
