"""Finite right strips and direct laps for rank-periodic-valleys.md."""

from itertools import combinations_with_replacement
from math import inf
from unittest import TestCase

from pruned_forest import positions


def valley(depth, bottom):
    return (*range(depth, 0, -1), *([0]*bottom), *range(1, depth+1))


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


def strips(depth, bottom):
    """Enumerate up to b followers with initial positions h through h+3."""
    y = valley(depth, bottom)
    for count in range(bottom+1):
        for start in combinations_with_replacement(range(depth, depth+4), count):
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
    def identities(self, states, h, bottom):
        start = states[0]
        self.assertGreaterEqual(len(start), bottom-1)
        split = not start or start[0] > h
        for j in range(1, bottom):
            self.assertEqual(start[j-1], h+split)
        if len(start) < bottom:
            self.assertTrue(split)
        elif split:
            self.assertGreaterEqual(start[bottom-1], h+2)
        else:
            self.assertEqual(start[bottom-1], h)
        for j in range(min(bottom, len(start))):
            self.assertEqual(states[-1-j][j], start[j])
        return split

    def test_strips(self):
        for depth in range(1, 6):
            for bottom in range(1, 9):
                kinds = {self.identities(states, depth, bottom)
                         for states in strips(depth, bottom)}
                self.assertEqual(kinds, {False, True})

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
                    d, b = s-a, e-s+1
                    if e+d >= len(y) or any(y[e+j] != y[s]+j for j in range(1, d+1)):
                        continue
                    states = [tuple(p[j][t] for j in range(i+1, min(n, i+b)+1))
                              for t in range(a-1, e+d+1)]
                    split = self.identities(states, y[a], b)
                    if i < n and b >= 2:
                        parities.add((n % 2, split))
        self.assertEqual(parities, {(q, r) for q in range(2) for r in range(2)})
