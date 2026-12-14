"""Check record annotations and join two pieces from the same packed lap."""

from collections import Counter, defaultdict
from itertools import product
from typing import NamedTuple

from snaperz import sweep


class Record(NamedTuple):
    start: int
    key: tuple
    a: int
    chi: bool
    h: int
    first_gap: int
    last_gap: int
    last_amount: int


def lap(n):
    x = (n,)+(0,)*(n-1)
    rows = [x]
    while (x := sweep(x)) != rows[0]:
        rows.append(x)
    return rows[:1]+rows[:0:-1]+rows[:1]


def records(rows, j):
    t = 0
    while t < len(rows)-1:
        start = t
        while t < len(rows)-1 and not rows[t][j]:
            t += 1
        if t == len(rows)-1:
            return
        g = t
        discharge = []
        a = 0
        while rows[t][j]:
            a += rows[t][j-1] == 0
            if j+1 == len(rows[t]) or not rows[t][j+1]:
                discharge.append(t)
            t += 1
        key = g-start, t-g, sum(rows[g-1][:j]), sum(rows[t][:j])
        assert discharge[-1] == t-1
        gap = t-1-g if len(discharge) == 1 else t-2-discharge[-2]
        yield Record(start, key, a, len(discharge) > 1, rows[g][j],
                     discharge[0]-g, gap, rows[t-1][j]-1)


def legal(rows, j, x, y):
    z, m, _, _ = x.key
    n = len(rows[0])
    previous = None
    for i in range(z+m+1):
        left, right = rows[x.start+i][:j], rows[y.start+i][j+1:]
        center = n-sum(left)-sum(right)
        if center < 0 or bool(center) != (z <= i < z+m):
            return False
        row = left+(center,)+right
        if previous is not None and sweep(row) != previous:
            return False
        previous = row
    return True


def verify(n, totals):
    rows = lap(n)
    for j in range(1, n):
        data = list(records(rows, j))
        groups = defaultdict(list)
        for x, y in zip(data, reversed(data)):
            _, m, p, q = x.key
            assert (x.a, x.chi) == (y.a, y.chi)
            assert x.last_amount == y.first_gap
            assert x.a+x.h == y.key[1] == m+p-q
            if x.chi:
                assert x.a == m-1-x.last_gap+x.last_amount
            totals["records"] += 1
            groups[x.key].append(x)
        for group in groups.values():
            for x, y in product(group, repeat=2):
                allowed = not y.chi or x.a == y.a
                assert legal(rows, j, x, y) == allowed
                totals["pairs"] += 1
                totals["reject"] += int(not allowed)
                totals["different_a_accepted"] += int(allowed and x.a != y.a)


if __name__ == "__main__":
    counts = Counter()
    for width in range(2, 26):
        verify(width, counts)
    print("Packed through 25", dict(counts))
