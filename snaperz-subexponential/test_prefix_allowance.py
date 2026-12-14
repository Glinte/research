"""Exhaustive tests of the two graph lifts and the ballot lower bound."""

from collections import defaultdict
import unittest

from prefix_allowance import excursions, extensions, labels
from prefix_blocks import BLOCK, FIRST, verify
from wall_stacks import Stacks


def names(w, h, mass):
    if h == 1:
        yield ()
        return
    for i in names(w, h-1, mass-1):
        for u in range(w.zeros(mass, i)):
            yield i+(u,)


def components(w, h, r, high):
    """Direct components of the two restricted graphs."""
    def included(x):
        b, g = w.birth(x)
        if high:
            if b == r:
                return g == 1 and x[-1] and w.turn(x)[-1]
            return b < r-1 or x[-1]
        return b < r-1 or b == r-1 and g == 1

    owner = {}
    for start in names(w, h, r):
        if start in owner or not included(start):
            continue
        owner[start] = start
        todo = [start]
        for x in todo:
            adjacent = [w.turn(x)]
            for s in range(w.birth(x)[0], r+1):
                y = w.outside(s, x)[0]
                if w.zeros(s, x) == 0 or w.zeros(s, y) == 0:
                    continue
                if s == r and not (x[-1] and y[-1]):
                    continue
                adjacent.append(y)
            for y in adjacent:
                if y not in owner and included(y):
                    owner[y] = start
                    todo.append(y)
    return owner


class AllowanceTests(unittest.TestCase):
    def test_components(self):
        w = Stacks()
        counts = [0, 0]
        for h in range(2, 7):
            for r in range(h+2, h+5):
                for high in (False, True):
                    low = components(w, h, r, high)
                    top = components(w, h+1, r+1+high, not high)
                    origins = defaultdict(set)
                    for x, root in low.items():
                        # Exactly the positive extensions of birth at most r.
                        if w.birth(x)[0] >= r:
                            continue
                        for u in range(1, w.zeros(r, x)):
                            origins[root].add(top[x+(u,)])
                            counts[high] += 1
                    self.assertTrue(all(len(v) == 1 for v in origins.values()))
        self.assertGreater(min(counts), 100)

    def test_extensions(self):
        def count(k, spare, i=1, used=0):
            if i > k:
                return 1
            return sum(count(k, spare, i+1, j)
                       for j in range(used, spare+i//2))

        for k in range(9):
            for spare in range(2, 6):
                self.assertEqual(extensions(k, spare), count(k, spare))

    def test_blocks(self):
        verify()
        for blocks in range(1, 7):
            h = FIRST+blocks*BLOCK
            d = 2+(h-FIRST)//2
            for r in range(BLOCK):
                self.assertEqual(labels(h-r, d+r), extensions(h-FIRST-r, 2))
            self.assertGreaterEqual(labels(h, d), excursions(d-2))
        self.assertEqual(labels(640, 17), 1)
        self.assertEqual(labels(640, 18), labels(192, 18))

    def test_invalid(self):
        for args in ((1, 0), (1, 1), (-1, 3), (192, 2.5)):
            with self.assertRaises(ValueError):
                labels(*args)
