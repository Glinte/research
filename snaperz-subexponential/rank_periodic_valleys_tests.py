"""Finite right strips and direct laps for rank-periodic-valleys.md."""

from itertools import combinations_with_replacement, product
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


def short_splits(y):
    """All pairs of observed B bits in three copies and a tick.

    Force J away from peaks and on peaks of duration three and five.
    Four followers suffice for the longest bottom opposite a double peak.
    Larger initial sites at follower i are frozen above max(Y)+i.
    """
    d = (len(y)-2)//3
    h = max(y)
    if y[d] != y[d+1]:
        return {(False, False)}
    states = {(row, ()) for row in combinations_with_replacement(range(y[0], h+6), 4)}
    for t in range(1, len(y)):
        old, new = y[t-1], y[t]
        force = False
        if old == new:
            a, b = t-1, t
            while a and y[a-1] == old:
                a -= 1
            while b+1 < len(y) and y[b+1] == old:
                b += 1
            if a and b+1 < len(y):
                force = max(y[a-1], y[b+1]) > old or b-a+1 in (3, 5)
        nxt = set()
        for row, bits in states:
            if (new > old and row[0] == old) or (force and row[0] != old):
                continue
            if t in (d+1, 2*d+1):
                bits += (row[0] > old,)
            for after in followers(row, new, True):
                nxt.add((after, bits))
        states = nxt
    return {bits for _, bits in states}


class ValleyTest(TestCase):
    def test_short_periods(self):
        exceptions = set()
        for d in range(2, 7):
            for moves in product((-1, 0, 1), repeat=d):
                if sum(moves) or moves[0] or not any(moves):
                    continue
                y = [0]
                for step in moves*3+(0,):
                    y.append(y[-1]+step)
                if any(a != b for a, b in short_splits(y)):
                    p = tuple(z-min(y) for z in y[:d])
                    exceptions.add(min(p[t:]+p[:t] for t in range(d)))
        self.assertEqual(exceptions, {(0, 0, 1, 1, 1, 1)})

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
