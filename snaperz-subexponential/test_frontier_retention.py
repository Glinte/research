from itertools import product
import unittest

from arithmetic_return_family import Family, exchange, sweep_power
from binary_mass_retiming import retiming_word_fast as dual
from frontier_retention import (
    drain_code, erase, marker_walk, retention, short_retention, triangle, untriangle,
)
from tail_clock import actions, append_inverse


class FrontierRetentionTests(unittest.TestCase):
    def test_drain_code(self):
        for k in range(7):
            for z in product(range(3), repeat=k):
                self.assertEqual(triangle(untriangle(z)), z)
                code = []
                count = 0
                for advance in actions(z):
                    if advance:
                        code.append(count)
                        count = 0
                    else:
                        count += 1
                self.assertEqual(drain_code(z), tuple(code))
                self.assertEqual(dual(triangle(code)), z)

    def test_arbitrary_schedules(self):
        for k in range(1, 8):
            for v in product(range(3), repeat=k):
                q = sum(v)+k
                x, g = marker_walk(v)
                w = retention(v)
                self.assertEqual(w, erase(v))
                self.assertEqual(w, short_retention(v))
                for m in (0, 5):
                    a = k+m
                    initial = (a,) + triangle(v)
                    self.assertEqual(exchange(initial), tuple(h+1 for h in v) + (m,))
                    result, _ = Family(3, q).step(initial)
                    self.assertEqual(result[0] == a, w is not None)
                    direct = dual(x + (m+g,))
                    self.assertEqual(result, (direct[0],) + sweep_power(direct[1:], 3))
                    if w is not None:
                        self.assertEqual(direct, (a,) + dual(triangle(w)))
                        self.assertEqual(retention(w), v)

    def test_odd_schedules(self):
        for r, count in ((3, 10), (5, 5), (7, 3)):
            for holds in product(range(count), repeat=r):
                v = tuple(t for a in holds for t in (0, a)) + (0,)
                w = retention(v)
                self.assertEqual(w, erase(v))
                if r == 3:
                    self.assertEqual(w, short_retention(v))
                if w is not None:
                    self.assertEqual(w[-2], v[-2])
                    self.assertEqual(erase(w), v)
                    self.assertEqual(sum(w), sum(v))

    def test_one_hold(self):
        for n, q in ((4, 5), (8, 15), (16, 435)):
            v = (0,)*(n+1) + (q-3, 0)
            self.assertEqual(retention(v), v)
            y = ()
            for _ in range(n):
                y = append_inverse(y)
            self.assertEqual(sweep_power((1,)*n, q), y)
            for delta in (-1, 1):
                self.assertIsNone(erase(v[:-2] + (q-3+delta, 0)))

    def test_binary(self):
        h = 10**200
        v = (0, h, 0, h*h, 0, 0, 0)
        self.assertEqual(short_retention(v), (0, h*h+2, 0, h-2, 0, 0, 0))
        self.assertEqual(drain_code(dual(triangle(v))), v)
        for f in (erase, retention, short_retention):
            with self.assertRaises(ValueError):
                f(())
            with self.assertRaises(ValueError):
                f((0, -1, 0))
