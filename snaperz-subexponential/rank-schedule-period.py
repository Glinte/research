"""Check the unit-gap discharge period and its delayed swap lemma."""

import argparse
from collections import Counter
from itertools import pairwise, product

from arithmetic_return_family import inverse_sweep

ENCODING = ("1", "00", "01")


def encode(groups):
    f = "".join(ENCODING[g] for g in groups)
    g = "".join(ENCODING[g][::-1] for g in groups)
    return f, g


def period(groups, p):
    """Check the specific period proved in the note, including short strings."""
    f, g = encode(groups)
    assert f[p:] == g[:max(0, len(f) - p)]
    marks = bytes(int(x > 0) for x in groups)
    ones = [i for i, t in enumerate(f) if t == "1"]
    h = f[:p].count("1")
    if len(f) <= p:
        q = len(marks)
    elif h == 0:
        q = 1
    elif h == len(ones):
        q = len(marks)
    else:
        span = h + sum((b - a - 1) // 2 for a, b in pairwise(ones[:h+1]))
        assert span <= p
        q = span * (h + 1)
        if 1 not in groups:
            q = h + 1
        if 2 not in groups:
            q = span
    assert 1 <= q <= p * (p + 1)
    if 1 not in groups or 2 not in groups:
        assert q <= p + 1
    assert marks[q:] == marks[:-q]
    return q


def words(depth):
    accepted = 0
    for length in range(1, depth + 1):
        for groups in product(range(3), repeat=length):
            f, g = encode(groups)
            for p in range(1, len(f)):
                if f[p:] == g[:-p]:
                    period(groups, p)
                    accepted += 1
    print("word checks", depth, accepted)


def quadratic(h):
    groups = []
    for i in range(1, h*(h+1) + 1):
        if i % h == 0:
            groups.append(1)
        groups.append(2 if i % (h+1) == 0 else 0)
    assert len(groups) == (h+1)**2
    assert sum(x > 0 for x in groups) == 2*h + 1
    assert period(groups * 2, h + 3) == len(groups)


def runs(col, start, stop):
    a = None
    for i in range(start, stop):
        if col[i]:
            if a is None:
                a = i
        elif a is not None:
            yield a, i
            a = None
    assert a is None


def letter(left, site, right, t, end, r):
    """Read the theorem hypotheses at a single episode."""
    if not right[t] or not right[end]:
        return None
    h = site[t]
    m = end - t
    a = left.count(0, t, end)
    b = m - a
    s = right.count(0, t, end)
    if s == 1:
        return 0 if min(m, a + h) >= r + 2 else None
    if s != 2 or right.index(0, t, end) != t + r or site[end-1] != r + 1:
        return None
    assert a == 2*r + 1
    if b == h == 2:
        return 1
    if min(b, h) >= 3:
        return 2
    return None


def successors(columns, site, intervals):
    """Read (length, adjusted length, initial right support) on actual runs."""
    left, x, right = columns[site-1:site+2]
    for t, end in intervals:
        assert not x[t-1] and x[t] and not x[end] and x.count(0, t, end) == 0
        a = left.count(0, t, end)
        assert a <= 1
        yield end-t, a+x[t], int(right[t] > 0)


def delay(columns, j, bounds, groups, r):
    """Follow all the successor runs to the first stop."""
    n = len(columns) - 1
    start, stop = bounds
    i = j + 1
    intervals = list(runs(columns[i], start, stop))
    f, g = encode(groups)
    assert len(intervals) == len(f)
    d = 0
    while True:
        data = list(successors(columns, i, intervals))
        m, star, u = zip(*data, strict=True)
        assert min(m) >= r + 1 and min(star) >= 2 and len(set(u)) == 1
        if not d:
            assert f == "".join(str(int(v != r + 1)) for v in m)
            assert g[:-1] == "".join(str(int(v != r + 1)) for v in star[1:])
            first_m, first_star = m, star
        else:
            assert m == first_m[d:] and star == first_star[:-d]
        if not u[0]:
            d += r - 1
            break
        if len(intervals) == 1:
            d += 1
            break
        intervals = [(a-1, b-1) for a, b in intervals[1:]]
        i += 1
        d += 1
    assert d <= n - j - 2
    assert all((first_star[t] == r+1) == (first_m[t+d] == r+1) for t in range(len(f)-d))
    period(groups, d + 1)
    return d + 1


def check(n, stats):
    row = (n,) + (0,) * (n-1)
    columns = [bytearray() for _ in row]
    while True:
        for x, v in zip(columns, row, strict=True):
            x.append(v)
        row = inverse_sweep(row)
        if row[0] == n:
            break
    for x in columns:
        x.append(0)
    columns.append(bytearray(len(columns[0])))
    for j in range(1, n-1):
        left, site, right = columns[j-1:j+2]
        for r in (1, 2):
            groups = []
            previous = start = -1
            for t, end in runs(site, 0, len(site)):
                key = None
                if t - previous == 1:
                    key = letter(left, site, right, t, end, r)
                if key is None:
                    if groups:
                        record(columns, j, start, previous, groups, r, stats[r])
                        groups = []
                else:
                    if not groups:
                        start = previous
                    groups.append(key)
                previous = end
            if groups:
                record(columns, j, start, previous, groups, r, stats[r])


def record(columns, j, start, stop, groups, r, counts):
    p = delay(columns, j, (start, stop), groups, r)
    counts["intervals"] += 1
    counts["groups"] += len(groups)
    counts["multiple"] += sum(x > 0 for x in groups)
    counts["mixed"] += int(0 in groups and (1 in groups or 2 in groups))
    counts["nonvacuous"] += int(p < len(encode(groups)[0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int, default=range(2, 32))
    parser.add_argument("--depth", type=int, default=9)
    args = parser.parse_args()
    words(args.depth)
    for h in range(1, 101):
        quadratic(h)
    counts = {1: Counter(), 2: Counter()}
    for n in args.widths:
        check(n, counts)
    for r, summary in counts.items():
        print(r, summary)
