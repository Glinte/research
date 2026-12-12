import unittest
from collections import Counter

from cut_time_anchor import EMPTY, Trace, decode, lift_cycles
from mass_prefix import project
from snaperz import height, states, sweep


def lap(x):
    y = x
    while True:
        y = sweep(y)
        yield y
        if y == x:
            return


def cycles(width):
    seen = set()
    for x in states(width):
        if x not in seen:
            orbit = tuple(lap(x))
            seen.update(orbit)
            yield orbit


class AnchorTests(unittest.TestCase):
    def test_windows(self):
        for n in range(2, 9):
            for x in states(n):
                for m in range(1, n):
                    u = project(x, m)
                    y = x
                    driver, trace = [], []
                    for _ in range(2 * n):
                        a, b = sweep(u), sweep(y)
                        driver.append(m - height(a))
                        if project(b, m) != a:
                            break
                        y, u = b, a
                        trace.append(n - height(y))
                    window = decode(x, m, Trace.pack(driver))
                    self.assertEqual(list(window.trace), trace)
                    self.assertEqual(window.trace.count(n-1), trace.count(n-1))
                    self.assertEqual(window.failed, len(trace) < len(driver))
                    self.assertEqual(window.join(u), y)
                    self.assertLess(window.increases, m)
                    self.assertLess(window.decreases, m)

    def test_both_directions(self):
        x = (4, 1, 0, 0, 0)
        driver = Trace.pack((1, 2, 3, 2, 1, 0)).repeat(10**100)
        window = decode(x, 4, driver)
        self.assertEqual((window.trace.length, window.failed), (12, True))
        self.assertEqual((window.increases, window.decreases), (3, 3))

    def test_huge_run(self):
        u, v = (2, 2, 0, 0), (3, 0, 0)
        copies = 10**400
        driver = Trace.pack((2, 2, 1)).repeat(copies)
        window = decode(u + v, 4, driver)
        self.assertFalse(window.failed)
        self.assertEqual(window.trace.length, 3 * copies)
        self.assertEqual(window.trace.count(6), 6 * copies // 5)
        self.assertEqual(window.join(u), u + v)

    def test_all_cycles(self):
        for n in range(2, 10):
            upper = tuple(cycles(n))
            for m in range(1, n):
                lower = {}
                census = {}
                for orbit in cycles(m):
                    u = orbit[-1]
                    for a in orbit:
                        lower[a] = u
                    driver = Trace.pack(m - height(a) for a in orbit)
                    census[u] = lift_cycles(m, n-m, driver)
                for orbit in upper:
                    u = project(orbit[-1], m)
                    for x in orbit:
                        u = sweep(u)
                        if project(x, m) != u:
                            break
                    else:
                        census[lower[u]][len(orbit), sum(x[-1] for x in orbit)] -= 1
                self.assertTrue(all(not any(row.values()) for row in census.values()))

    def test_silent_cycle(self):
        self.assertEqual(lift_cycles(4, 3, Trace.pack((2, 2, 1))),
                         Counter({(15, 6): 1, (6, 3): 1, (3, 3): 1, (3, 0): 1}))

    def test_empty_and_domain(self):
        x = (2, 0)
        self.assertEqual(decode(x, 1, EMPTY).join((1,)), x)
        with self.assertRaises(ValueError):
            decode(x, 2, EMPTY)
        with self.assertRaises(ValueError):
            lift_cycles(2, 2, EMPTY)
        with self.assertRaises(ValueError):
            Trace.letter(1).repeat(-1)
