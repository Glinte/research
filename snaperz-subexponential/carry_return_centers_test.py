"""Exhaustive small checks for the two terminal ends of an erasure gap."""

import unittest

from arithmetic_return_family import inverse_sweep
from carry_return_centers import Queries
from crossing_duality import retiming_word
from snaperz import reference_count, states, sweep


def power(x, t):
    for _ in range(abs(t)):
        x = (inverse_sweep if t < 0 else sweep)(x)
    return x


class CenterTests(unittest.TestCase):
    def test_gap(self):
        engine = Queries()
        for m in range(1, 9):
            for u in states(m):
                length, end = 1, sweep(u)
                while not end[-1] and end != u:
                    length += 1
                    end = sweep(end)
                if not end[-1]:
                    with self.assertRaises(ValueError):
                        engine.gap(u)
                    continue
                y, target = power(u, m), retiming_word(u)
                possible = []
                for d in range(2*length-1):
                    if y == target:
                        possible.append(d)
                    y = sweep(y)
                self.assertLessEqual(len(possible), 1)
                self.assertEqual(engine.gap(u), (length, end, next(iter(possible), None)))

    def test_suffix_split_and_midpoint(self):
        engine = Queries()
        for m in range(1, 8):
            for u in states(m):
                try:
                    length, _, candidate = engine.gap(u)
                except ValueError:
                    continue
                for k in range(1, 4):
                    for v in states(k):
                        x = u+v
                        y, target = power(x, m), retiming_word(x)
                        for d in range(2*length-1):
                            if d == candidate:
                                got, half, z = engine._suffix(u, v, 0, d)
                                self.assertEqual(z, power(v, half))
                                self.assertEqual(got is not None, y == target)
                                if got is not None and got['period'] % 2 == 0:
                                    bit = power(x, (d-k+1)//2)[-1]
                                    self.assertEqual(got['epsilon'], bit)
                            else:
                                self.assertNotEqual(y, target)
                            y = sweep(y)

    def test_power(self):
        engine = Queries()
        for n in range(1, 6):
            for x in states(n):
                p = 1
                y = sweep(x)
                while y != x:
                    y = sweep(y)
                    p += 1
                huge = 10**120 + 13
                self.assertEqual(engine.power(x, huge), power(x, huge % p))

    def test_packed(self):
        for n in range(1, 31):
            class Smaller(Queries):
                def first(self, x):
                    assert len(x) < n
                    return super().first(x)

                def previous(self, x, cap):
                    assert len(x) < n
                    return super().previous(x, cap)

                def power(self, x, count):
                    assert len(x) < n
                    return super().power(x, count)

            self.assertEqual(Smaller().packed(n), reference_count(n))
        for n in (0, -1, 1.0, False):
            with self.assertRaises(ValueError):
                Queries().packed(n)
