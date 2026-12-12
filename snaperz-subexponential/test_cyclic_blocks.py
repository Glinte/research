import unittest
from itertools import product
from math import lcm

from cyclic_blocks import Product, block, guards, lower_bound
from cyclic_fuss import binary_return, rotate, sweep
from fuss_sweep import sweep as finite
from reflection_bridge import tail_suffix_triangle
from snaperz import sweep as ordinary


class Tests(unittest.TestCase):
    def test_isolated_periods(self):
        for k in (1, 2):
            for m in range(5-k, 16):
                x = block(m, k)
                n = k*m
                a = [0]*n
                for i, d in enumerate(x):
                    a[i*k-d] += k
                v = tail_suffix_triangle(a)
                self.assertEqual(v, (2,)+(1,)*(k-1)+(n-k-1,)+(0,)*(n-k-1))
                clock = Product(x, k)
                self.assertEqual(binary_return(x, k), (x, clock.period))
                z = v
                for t in range(clock.period):
                    y = clock.at(t)
                    self.assertEqual(y[0], 0)
                    self.assertTrue(min(y[2:]) >= 1)
                    self.assertEqual(max(y) == 1, t == 0)
                    w = finite(tuple(k*i-d for i, d in enumerate(y)), k)
                    self.assertEqual(tuple(k*i-a for i, a in enumerate(w)), clock.at(t+1))
                    for s in range(k):
                        if t or s:
                            self.assertNotEqual(v, z)
                        z = ordinary(z)
                self.assertEqual(v, z)

    def test_assembly(self):
        for k in (1, 2):
            a = 5-k
            base = block(a, k)+block(a+1, k)+block(a+2, k)+block(a, k)
            for offset in range(0, len(base), 3):
                x = rotate(base, offset)
                clock = Product(x, k)
                self.assertEqual(clock.period, 105)
                self.assertEqual(binary_return(x, k), (x, clock.period))
                y = x
                for t in range(105):
                    self.assertEqual(clock.at(t-105), y)
                    y = sweep(y, k)

    def test_jump(self):
        widths = range(3, 21)
        x = tuple(v for m in widths for v in block(m, 2))
        clock = Product(x, 2)
        self.assertEqual(clock.period.bit_length(), 97)
        self.assertEqual(clock.period, lcm(*(binary_return(block(m, 2), 2)[1] for m in widths)))
        t = -2**5000+123
        self.assertEqual(clock.at(t+1), sweep(clock.at(t), 2))
        self.assertEqual(clock.at(t+clock.period), clock.at(t))

    def test_constraints(self):
        for k in (1, 2):
            for m in range(2, 10):
                for x in product((0, 1), repeat=m):
                    if not any(x) or all(x):
                        continue
                    _, t = binary_return(x, k)
                    for g in guards(x, k):
                        if t <= g.through:
                            self.assertTrue(g.q and t % g.q == 0)
                    self.assertLessEqual(lower_bound(x, k), t)
                    self.assertLessEqual(lower_bound(x, k, 1), t)
        for k, expected in ((1, 30), (2, 44)):
            x = (0,)+sum((block(m, k) for m in (5, 6, 7, 8, 4, 5, 6)), ())
            self.assertEqual(lower_bound(x, k), expected)
            for h in range(1, 2*len(x)+1):
                forced = guards(x, k, h)
                lo = next(t for t in range(k*6, 2*len(x)+1)
                          if all(t > g.through or (g.q and t % g.q == 0) for g in forced))
                self.assertEqual(lower_bound(x, k, h), lo)

    def test_reject(self):
        with self.assertRaises(ValueError):
            Product((0, 1), 2)
        with self.assertRaises(ValueError):
            Product((0, 1, 1), 1)
        with self.assertRaises(ValueError):
            Product((0, 1, 1), 3)
        with self.assertRaises(ValueError):
            guards((1, 1), 2)
