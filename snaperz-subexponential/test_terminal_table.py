import unittest

from snaperz import states, sweep
from terminal_component import packed
from terminal_passage import literal, one
from terminal_table import Table, dyads, origin, row
from test_terminal_atoms import vertices


class TableTest(unittest.TestCase):
    def test_alignment(self):
        for a in range(24):
            for b in range(a, 81):
                j = a
                for i, size in dyads(a, b):
                    self.assertEqual(i, j)
                    self.assertEqual(i % size, 0)
                    self.assertEqual(size & (size-1), 0)
                    j += size
                self.assertEqual(b, j)

    def test_packed(self):
        for n in range(1, 25):
            expected = packed(n)
            for margin, leaf, direct in [(1, 1, 0), (4, 9, 50)]:
                t = Table(margin, leaf, direct)
                got = t.packed(n)
                for k, v in vars(got).items():
                    self.assertEqual(v, expected[k])
                if n >= 2:
                    self.assertEqual(row(origin(n)), (n,)+(0,)*(n-1))
            if n == 21:
                self.assertGreater(t.work["left"], 0)

    def test_arbitrary_powers(self):
        t = Table(2)
        for n in range(1, 7):
            for i, x in enumerate(states(n)):
                limit = 50+i % 11
                for watch in (False, True):
                    self.assertEqual(t.power(x, limit, watch, i**2),
                                     literal(x, limit, watch))
        self.assertGreater(t.work["exact"], 0)

    def test_large_power(self):
        t = Table(2)
        ticks = 2**103+23
        for x in [(3, 1, 0, 2, 0, 0), (3, 1, 0, 2, 0, 0, 1), (6, 0, 0, 0, 0, 0)]:
            p, y = 1, sweep(x)
            while y != x:
                y = sweep(y)
                p += 1
            expected = literal(x, ticks % p)
            self.assertEqual(t.power(x, ticks), expected)
            result = t.power(x, ticks, True, 61)
            self.assertEqual(result, expected if literal(x, p, True) else None)
        self.assertLess(t.work["turns"], 2000)

    def test_right_reuse(self):
        t = Table(1)
        for v in vertices(8):
            p = one(v)
            small, x, r = p.reduce()
            if r and not x:
                t.cache[small.start, 1] = small
                reused, stop = t._block(v, 0, 0, 1, "power")
                self.assertEqual(reused, p)
                self.assertFalse(stop)
                break
        self.assertEqual(t.work["right"], 1)

    def test_rejects_bad_settings(self):
        with self.assertRaises(ValueError):
            Table(0)
        with self.assertRaises(ValueError):
            Table().packed(0)
