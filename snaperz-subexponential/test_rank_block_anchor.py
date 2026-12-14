"""Reconstruct a pair of boundary clocks using one short neighboring block."""

from bisect import bisect_left
from itertools import accumulate
from random import Random
from unittest import TestCase

from test_rank_block_mass import lap


def read_clocks(n, right, due, forward, backward):
    """Recover both prefixes without the block row. All indices are relative."""
    left = right + forward[0]
    assert len(due) == forward[0]
    result = [(n-left, n-right)]
    for t, mass in enumerate(forward[1:], 1):
        advance = bisect_left(due, t+1) if due else 1
        right += advance
        due = due[advance:]
        for a in range(max(left, right)+1, right+mass+1):
            due.append(t + backward[a-1])
        left = right + mass
        assert len(due) == mass
        assert not due or due[0] > t
        result.append((t+n-left, t+n-right))
    return result


def long_read(prefix, forward, backward):
    """Rebuild departure times using only the preceding left prefix word."""
    n = len(prefix)-1
    clocks = [i-value for i, value in enumerate(prefix)]
    left = clocks[-1]
    right = left-forward[0]
    due = [
        bisect_left(clocks, a) - n + backward[a-1]
        for a in range(right+1, left+1)
    ]
    return read_clocks(n, right, due, forward, backward)


def check_partition(rows, cuts, index, t, budget, k):
    n, p = len(rows[0])-1, len(rows)
    v = t-n

    def mass(i, start, length):
        l, r = cuts[i:i+2]
        return [rows[u % p][r]-rows[u % p][l] for u in range(start, start+length)]

    def reflected(i, start, length):
        return mass(i, 1-start-length, length)[::-1]

    if index < budget:
        left, begin = [0]*(n+1), 0
    else:
        i = next(j for j in range(index-budget, index)
                 if mass(j, v, 1)[0] <= n//budget)
        begin = i+1
        # The only extra data at the chosen block are its right clock
        # and a monotone list of no more than n//budget deadlines.
        actual = [u+n-rows[(v+u) % p][cuts[begin]] for u in range(n+1)]
        right = actual[0]
        forward = mass(i, v, n+1)
        due = [bisect_left(actual, right+j+1) for j in range(forward[0])]
        pairs = read_clocks(n, right, due, forward, reflected(i, v, 2*n+1))
        left = [b for _, b in pairs]
    for j in range(begin, index):
        left = [a+b for a, b in zip(left, mass(j, v, n+1), strict=True)]
    assert left == [rows[(v+u) % p][cuts[index]] for u in range(n+1)]
    found = long_read(left, mass(index, t, k), reflected(index, t, k+n))
    a, b = cuts[index:index+2]
    assert found == [(rows[u % p][a], rows[u % p][b]) for u in range(t, t+k)]
    return index-begin


class AnchorTests(TestCase):
    def test_partitions(self):
        rng = Random(116)
        distances = set()
        for n in (1, 2, 5, 6, 9, 12, 16, 19, 21):
            rows = [tuple(accumulate(x, initial=0)) for x in lap(n)]
            for t in range(min(len(rows), 80)):
                cuts = [0, *(j for j in range(1, n) if rng.randrange(3)), n]
                for i in range(len(cuts)-1):
                    for budget in {1, 3, n}:
                        distances.add(check_partition(rows, cuts, i, t, budget, 3*n+1))
        self.assertTrue({0, 1, 2}.issubset(distances))

    def test_every_block(self):
        for n in range(1, 14):
            rows = [tuple(accumulate(x, initial=0)) for x in lap(n)]
            for t in range(len(rows)):
                for r in range(1, n+1):
                    for l in range(r):
                        grid = sorted({0, l, r, n})
                        check_partition(rows, grid, grid.index(l), t, 1, n+1)
