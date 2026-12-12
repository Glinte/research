from itertools import accumulate, permutations
import unittest

from depth_layers import (capped_count, capped_inverse, depths, layer_period,
                          layer_power, layered, state)
from snaperz import reference_count, states, sweep


def literal(d, h):
    a = list(d)
    for i in range(1, len(a)):
        if (a[i-1] == h and a[i] >= h
                and (i+1 == len(a) or a[i+1] <= h+1)):
            a[i] = h + (a[i] == h)
    return tuple(a)


def heights(x):
    return tuple(accumulate(a-1 for a in x[:-1]))


class DepthTests(unittest.TestCase):
    def test_powers(self):
        for n in range(1, 9):
            for x in states(n):
                d = depths(x)
                for h in range(n):
                    lap = [d]
                    y = literal(d, h)
                    while y != d:
                        lap.append(y)
                        y = literal(y, h)
                    self.assertEqual(len(lap), layer_period(d, h))
                    for t in (1, -1, 7, -(1 << 300)+5):
                        self.assertEqual(layer_power(d, h, t), lap[t % len(lap)])

    def test_order_and_cap(self):
        for n in range(1, 10):
            for x in states(n):
                self.assertEqual(layered(x, range(n-1)), sweep(x))
                d = depths(x)
                self.assertEqual(max(d), max(heights(x), default=0))
                for k in range(max(d), n):
                    y = layered(x, range(k))
                    self.assertEqual(capped_inverse(heights(y), k), heights(x))
                    self.assertLessEqual(max(depths(y)), k)

    def test_root_orders(self):
        for n in range(2, 8):
            root = tuple(range(n))
            p = reference_count(n)["period"]
            for order in permutations(range(n-1)):
                d = root
                for t in range(1, p+1):
                    for h in order:
                        d = literal(d, h)
                    self.assertEqual(d == root, t == p)

    def test_top_surgery(self):
        for n in range(2, 10):
            for x in states(n):
                if max(depths(x)) == n-1:
                    continue
                y = sweep(x)
                if y[0] == n:
                    y = sweep(y)
                self.assertEqual(layered(x, range(n-2)), y)
        for n in range(2, 33):
            self.assertEqual(capped_count(n), reference_count(n))

    def test_maximum_order_and_domains(self):
        for n in range(1, 34):
            for h in range(n):
                d = tuple(range(h)) + (h,)*(n-h)
                self.assertEqual(layer_period(d, h), 1 << (n-h-1).bit_length())
                self.assertEqual(depths(state(d)), d)
        with self.assertRaises(ValueError):
            capped_count(1)
        with self.assertRaises(ValueError):
            layer_power((0,), 0, 0.5)
