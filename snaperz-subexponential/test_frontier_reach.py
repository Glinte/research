import unittest

from arithmetic_return_family import inverse_sweep
from frontier_reach import first_extension, reach, tower, window
from snaperz import states


class FrontierReachTests(unittest.TestCase):
    def test_all_windows(self):
        for n in range(1, 10):
            for x in states(n):
                a, m, z = tower(x)
                e = sum(z)
                self.assertEqual(a+m+e, n)
                samples = window(x)
                self.assertEqual(len(samples), n+m)
                y = x
                for t, r in enumerate(samples):
                    self.assertEqual(r, reach(y))
                    if t == m:
                        self.assertEqual(y, ((a+m, 0) + z)[:n])
                    if t >= m+e:
                        j = t-m-e
                        self.assertLessEqual(sum(y[:j]), e+j)
                        self.assertGreaterEqual(r, j+1)
                    y = inverse_sweep(y)

    def test_compositions(self):
        for n in range(2, 13):
            for cut in range(1 << (n-1)):
                cells = [1]
                for i in range(n-1):
                    if cut & (1 << i):
                        cells.append(1)
                    else:
                        cells[-1] += 1
                a, *u = cells
                if a < 2:
                    continue
                m = len(u)
                y = tuple(cells) + (0,)*(n-len(cells))
                t = first_extension(u)
                limit = n-a+m+1
                self.assertLessEqual(t, limit)
                for _ in range(t):
                    self.assertLess(reach(y), m+2)
                    y = inverse_sweep(y)
                self.assertEqual(reach(y), m+2)
                if all(sum(u[-j:]) < 2*j for j in range(1, m+1)):
                    self.assertEqual(t, limit)

    def test_long_head(self):
        self.assertEqual(first_extension(()), 1)
        self.assertEqual(first_extension((1,)*128), 257)
        self.assertEqual(first_extension((3, 3, 1, 1)), 13)
        self.assertEqual(first_extension((2, 2, 2)), 1)
        with self.assertRaises(ValueError):
            first_extension((2, 0, 3))
