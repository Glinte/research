import unittest
from collections import Counter
from random import Random

from depth_layers import depths, state
from rank_contour import Tour
from rank_surface import (
    chords,
    classes,
    corners,
    count,
    cross,
    incident,
    intervals,
    row,
    squares,
)
from snaperz import reference_count, states, sweep


class RankSurfaceTests(unittest.TestCase):
    def test_squares(self):
        for n in range(2, 9):
            counts = Counter()
            for s in squares(n):
                for v, sign in corners(s):
                    counts[v] += 1
                    self.assertIn((s, sign), list(incident(v)))
                self.assertLessEqual(len(row(s)), 4*(n-1)**2)
            self.assertEqual(sum(counts.values()), sum(len(list(incident(depths(x)))) for x in states(n)))

    def test_alternating_form(self):
        for n in range(2, 8):
            t = Tour(n)
            links = {s: list(chords(t, s)) for s in squares(n)}
            for q, a in links.items():
                self.assertLessEqual(len(a), 4)
                target = row(q)
                self.assertEqual(target, {s: x for s, b in links.items() if (x := cross(a, b))})

    def test_implicit_row(self):
        rng = Random(31)
        for n in (19, 41, 63):
            t = Tour(n)
            v = t.state(rng.randrange(t.size))
            s = next(incident(v))[0]
            other = row(s)
            a = list(chords(t, s))
            for u, f in list(other.items())[:5]:
                self.assertEqual(f, cross(a, list(chords(t, u))))
                self.assertEqual(row(u)[s], -f)
            for x, y, sign in intervals(t, s):
                self.assertTrue(1 <= x < y <= t.size)
                self.assertIn(sign, (-1, 1))

    def test_classes(self):
        for n in range(2, 9):
            t = Tour(n)
            ranges, k = classes(n)
            codes = {}
            start = 0
            for a, b, label in ranges:
                self.assertEqual(start, a)
                start = b
                for j in range(a, b):
                    codes[t.state((j-(n-1)) % t.size)] = label
            self.assertEqual(start, t.size)
            self.assertEqual(codes[t.root], 0)
            seen = set()
            while codes:
                first = next(iter(codes))
                word = state(first)
                x = word
                color = codes[first]
                self.assertNotIn(color, seen)
                seen.add(color)
                while True:
                    self.assertEqual(codes.pop(depths(x)), color)
                    x = sweep(x)
                    if x == word:
                        break
            self.assertEqual(len(seen), k)

    def test_count(self):
        for n in range(1, 9):
            self.assertEqual(count(n), reference_count(n))
