import unittest
from collections import Counter

from cut_time_anchor import EMPTY, Trace
from cut_time_lifts import census
from mass_prefix import project
from snaperz import height, states, sweep


def driver(u, ticks):
    for _ in range(ticks):
        u = sweep(u)
        yield len(u) - height(u)


def literal(x, mass, ticks):
    u = project(x, mass)
    bit = 0
    for i in range(ticks):
        u, x = sweep(u), sweep(x)
        if project(x, mass) != u:
            return i, bit
        bit ^= x[-1]
    return ticks, bit


class LiftTests(unittest.TestCase):
    def test_all_lifts(self):
        for n in range(2, 9):
            for m in range(1, n):
                for h in (0, 3, 25):
                    actual = {u: Counter() for u in states(m)}
                    for x in states(n):
                        actual[project(x, m)][literal(x, m, h)] += 1
                    for u, row in actual.items():
                        self.assertEqual(census(u, n-m, Trace.pack(driver(u, h))), row)

    def test_huge_program(self):
        copies = 10**120
        program = Trace.pack((2, 2, 1)).repeat(copies)
        self.assertEqual(census((2, 2, 0, 0), 3, program),
                         Counter({(0, 0): 20, (3, 0): 10, (3, 1): 4,
                                  (6, 0): 4, (9, 0): 1, (3*copies, 0): 9}))

    def test_domain(self):
        with self.assertRaises(ValueError):
            census((1,), 0, EMPTY)
        with self.assertRaises(ValueError):
            census((0,), 1, EMPTY)
