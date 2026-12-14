"""Check valley resets, diagonal predictions and subsequent strip motion."""

from itertools import combinations_with_replacement
from math import inf
from unittest import TestCase

from pruned_forest import positions
from rank_follower_chain_tests import diagonals
from rank_follower_reset import Strip, census, descents, initialize, read


class ResetTest(TestCase):
    def test_staircase(self):
        for b in range(1, 10):
            for d in range(1, 10):
                for r in (d+1, d+2, d+5, d+10):
                    strip = initialize(d, 0, b)
                    staggered = (1,)*(b-1)+(r,)
                    for row in diagonals(staggered):
                        w = len(strip.known)
                        self.assertEqual(row[:w], strip.known)
                        self.assertGreaterEqual(row[w], strip.floor)

    def test_floor(self):
        for width in range(4):
            for initial in combinations_with_replacement(range(6), width+2):
                for floor in range(initial[width]+1):
                    for y in range(initial[0]+1):
                        new = []
                        left = y
                        for i, x in enumerate(initial[:-1]):
                            left = x+(x == left and initial[i+1] > x)-(x == left+1)
                            new.append(left)
                        strip = Strip(initial[:width], floor).advance(y)
                        k = len(strip.known)
                        self.assertEqual(tuple(new[:k]), strip.known)
                        self.assertGreaterEqual(new[k], strip.floor)

    def test_packed(self):
        for n in range(2, 24):
            p = positions(n)
            for i, y in p.items():
                for v in descents(y):
                    g, h = y[v.start], y[v.end]
                    if g <= h:
                        continue
                    strip = initialize(g, h, v.count)
                    for t, bit in read(y, v):
                        self.assertEqual(bit, i == n or p[i+1][t] > y[t])
                        w = len(strip.known)
                        self.assertEqual(strip.known,
                                         tuple(p[i+j][t] for j in range(1, w+1)))
                        next_site = p[i+w+1][t] if i+w < n else inf
                        self.assertGreaterEqual(next_site, strip.floor)
                        if t+1 < len(y):
                            strip = strip.advance(y[t+1])
        self.assertEqual(census(positions(16)), (184, 55, 955, 94, 43))

    def test_arbitrary_low_word(self):
        # The head stays below the cutoff 12-5 for this entire interval.
        strip = initialize(12, 4, 5)
        for t in range(1000):
            head = min(strip.known[0], (t % 8))
            strip = strip.advance(head)
            self.assertEqual(len(strip.known), 4)
            self.assertEqual(strip.floor, 13)
