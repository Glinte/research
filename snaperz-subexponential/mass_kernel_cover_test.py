from itertools import combinations_with_replacement
from math import inf
from unittest import TestCase

from mass_kernel_cover import erasure, scanner
from rank_cover import step
from snaperz import states, sweep


def direct(x, i):
    times = [inf]*(i-1)
    visited = set()
    tick = 0
    while i > 1 and (x, i) not in visited:
        visited.add((x, i))
        tick += 1
        x = step(x)
        if x[i-1]-x[i-2] <= 1:
            i -= 1
            times[i-1] = tick
    return tuple(times)


def deletion(x):
    seen = set()
    while x and x not in seen:
        seen.add(x)
        x = sweep(x)
        if x[-1]:
            x = x[:-1]
    return inf if x else len(seen)


class ScannerTest(TestCase):
    def check_row(self, x):
        for i in range(1, len(x)+1):
            times, groups = scanner(x, i)
            self.assertEqual(times, direct(x, i))
            if len(times):
                self.assertEqual(times[0], i-1+sum(g.free for g in groups))
            self.assertTrue(all(g.site == x[i-1]-k for k, g in enumerate(groups)))
            self.assertTrue(all(g.free <= g.idle for g in groups))

    def test_isolated_rows(self):
        for w in range(1, 7):
            for x in combinations_with_replacement(range(6), w):
                self.check_row(x)

    def test_all_catalan(self):
        for w in range(1, 9):
            for x in states(w):
                ranks = tuple(j for j, a in enumerate(x) for _ in range(a))
                self.check_row(ranks)
                self.assertEqual(erasure(x), deletion(x))

    def test_proper_right_slice(self):
        # The first marked pile may contain additional higher ranks.
        self.check_row((3, 5, 5, 5, 6, 8, 8, 10))
        self.assertEqual(scanner((0, 0, 5, 5, 5), 4)[0], (inf, inf, 1))

    def test_bad_rows(self):
        for x, i in [((0,), 0), ((0, 1), 3), ((0, -1), 1), ((), 1)]:
            with self.assertRaises(ValueError):
                scanner(x, i)
        with self.assertRaises(ValueError):
            erasure((0, 2))
