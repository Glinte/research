"""Two cells of a straight-valley chain and the intervening diagonal gates."""

from itertools import combinations_with_replacement
from math import inf
from unittest import TestCase

from pruned_forest import positions
from rank_fringes import plateaus


def diagonals(row, i=1):
    """From staggered inputs to a common time, with an open right edge."""
    if i == len(row):
        yield row
        return
    for outside in ((row[-1], inf) if row[-1] == row[-2] else (inf,)):
        new = [*row, outside]
        for j in reversed(range(i, len(row))):
            x, l = row[j], row[j-1]
            new[j] = x+(x == l and new[j+1] > x)-(x == l+1)
        yield from diagonals(tuple(new[:-1]), i+1)


def labels(row):
    """All (bottom duration, frozen height) matching this endpoint at h=0."""
    for b in range(1, len(row)+1):
        if all(x == 0 for x in row[:b]):
            yield b, 1
        if row[b-1] >= 2 and all(x == 1 for x in row[:b-1]):
            yield b, row[b-1]


def rule(b, r, c, s):
    if r == 1 or s == 1:
        return r == s
    if b == 1 or c == 1:
        return b == c and r == s
    if b == c == 2:
        return r == s and r >= 3
    return (c >= 3) == (r == 2) and (b >= 3) == (s == 2)


def valleys(y):
    """Maximal straight valleys adjacent to a duration-two peak [t,t+2)."""
    for t, e in plateaus(y):
        if e != t+2 or t == 0 or e >= len(y):
            continue
        if y[t-1] >= y[t] or y[e] >= y[t]:
            continue

        def side(start, step):
            a = start
            while 0 <= a+step < len(y) and y[a+step] < y[a]:
                a += step
            b = a
            while 0 <= b+step < len(y) and y[b+step] == y[b]:
                b += step
            if 0 <= b+step < len(y) and y[b+step] > y[b]:
                return abs(b-a)+1, a

        left = side(t, -1)
        right = side(t+1, 1)
        if left and right:
            yield t, left, right


class ChainTest(TestCase):
    def test_triangles(self):
        used = set()
        for row in combinations_with_replacement(range(6), 6):
            for b, r in labels(row):
                for ordinary in diagonals(row):
                    for c, s in labels(ordinary):
                        self.assertTrue(rule(b, r, c, s))
                        used.add((b, c))
        self.assertTrue(all((i, j) in used for i in range(1, 7) for j in range(1, 7)))

    def test_packed(self):
        changes = set()
        for n in range(2, 24):
            p = positions(n)
            for i, y in p.items():
                for t, (b, a), (c, _) in valleys(y):
                    # On the left choose the first tick of the shortest
                    # valley ending at t. On the right use t+1 itself.
                    start = a-b
                    r = p[i+b][start]-y[t] if i+b <= n else inf
                    s = p[i+c][t+1]-y[t] if i+c <= n else inf
                    self.assertTrue(rule(b, r, c, s))
                    if r != s:
                        changes.add((b == 2, c == 2))
        self.assertEqual(changes, {(True, False), (False, True)})
