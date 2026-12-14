"""Finite right strips and direct laps for rank-periodic-valleys.md."""

from itertools import combinations_with_replacement
from math import inf
from unittest import TestCase

from pruned_forest import positions


def valley(h, k, bottom):
    return (*range(h, 0, -1), *([0]*bottom), *range(1, k+1))


def followers(row, y, open_end):
    """Update from Y's new position, with a free exterior after the strip."""
    out = []
    for i, old in enumerate(row):
        if old < y:
            return
        if old == y:
            if i+1 == len(row):
                if open_end:
                    yield (*out, old)
                yield (*out, old+1)
                return
            new = old + (row[i+1] > old)
        else:
            new = old - (old == y+1)
        out.append(new)
        y = new
    yield tuple(out)


def strips(h, k, bottom):
    """Keep up to b followers, with choices near each relevant height."""
    y = valley(h, k, bottom)
    high = max(h, k)
    sites = sorted({h, h+1, h+2, high+1, high+2})
    for count in range(bottom+1):
        for start in combinations_with_replacement(sites, count):
            paths = [[start]]
            for t, site in enumerate(y):
                next_paths = []
                for states in paths:
                    row = states[-1]
                    z = row[0] if row else inf
                    if t and site == y[t-1] and z != site:
                        continue  # bottom J
                    if t and site > y[t-1] and z < site:
                        continue  # right move
                    for new in followers(row, site, count == bottom):
                        next_paths.append([*states, new])
                paths = next_paths
                if not paths:
                    break
            yield from paths


class ValleyTest(TestCase):
    def identities(self, states, h, k, bottom):
        start = states[0]
        self.assertGreaterEqual(len(start), bottom-1)
        r = states[1][bottom-1] if len(start) == bottom else inf
        self.assertGreater(r, max(h, k))
        for j in range(1, bottom):
            self.assertEqual(start[j-1], h+(r > h+1))
            self.assertEqual(states[-j][j-1], k+(r > k+1))
        if len(start) == bottom:
            self.assertEqual(start[-1], r-(r == h+1))
            self.assertEqual(states[-bottom][-1], r-(r == k+1))
            self.assertTrue(all(row[-1] == r for row in states[1:-bottom]))
        return r > h+1, r > k+1

    def test_strips(self):
        for h in range(1, 6):
            for k in range(1, 6):
                for bottom in range(1, 9):
                    kinds = {self.identities(states, h, k, bottom)
                             for states in strips(h, k, bottom)}
                    self.assertEqual(kinds, {(True, True), (h < k, h > k)})

    def test_packed(self):
        parities = set()
        for n in range(2, 20):
            p = positions(n)
            for i, y in p.items():
                for a in range(1, len(y)-2):
                    if y[a+1] != y[a]-1:
                        continue
                    s = a+1
                    while s+1 < len(y) and y[s+1] < y[s]:
                        s += 1
                    e = s
                    while e+1 < len(y) and y[e+1] == y[s]:
                        e += 1
                    b = e-s+1
                    while e+1 < len(y) and y[e+1] > y[e]:
                        e += 1
                        states = [tuple(p[j][t] for j in range(i+1, min(n, i+b)+1))
                                  for t in range(a-1, e+1)]
                        split, _ = self.identities(states, y[a], y[e], b)
                        if i < n and b >= 2:
                            parities.add((n % 2, split))
        self.assertEqual(parities, {(q, r) for q in range(2) for r in range(2)})
