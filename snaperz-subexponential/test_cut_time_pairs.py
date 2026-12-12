import unittest

from arithmetic_return_family import inverse_sweep
from controlled_peak import positions
from cut_time_pairs import paired_exit
from defect_front import front
from mass_prefix import project
from snaperz import states, sweep


class PairTests(unittest.TestCase):
    def check_exit(self, x, m):
        result = paired_exit(x, m)
        self.assertLessEqual(result.joint_steps, 2*m)
        u = project(x, m)
        y = x
        t = 0
        while True:
            t += 1
            a, b = sweep(u), sweep(y)
            if result.cut is not None and (result.clock is None or
                                           result.joint_steps < t < result.contact):
                j = result.cut
                self.assertEqual(b, sweep(y[:j]) + sweep(y[j:]))
            if project(b, m) != a:
                self.assertEqual(result.clock, t)
                product = (0 if result.cut is None else
                           result.contact - result.joint_steps - 1)
                self.assertGreaterEqual(product, t-1-2*m)
                return t
            if b == x:
                self.assertIsNone(result.clock)
                self.assertIsNotNone(result.cut)
                return None
            u, y = a, b

    def test_native_upper(self):
        for n in range(4, 11, 2):
            for x in states(n):
                if front(x) is not None:
                    continue
                p = positions(x)
                for k in range(2, n, 2):
                    a, b = self.check_exit(x, k), self.check_exit(x, k+1)
                    g, d = p[k]-p[k-1], p[k+1]-p[k]
                    self.assertLessEqual(d, 1)
                    if g >= 2 or (g, d) == (0, 0):
                        self.assertEqual(a, b)
                    elif g == 1:
                        self.assertTrue(b <= a <= b+k)
                    else:
                        self.assertEqual(a, 1)
                        self.assertGreater(b, 1)

    def test_sharp_difference(self):
        for k in range(2, 66, 2):
            u = (k,) + (0,)*(k-1)
            for _ in range(k):
                u = inverse_sweep(u)
            x = u[:-1] + (3, 1, 0, 0, 0)
            self.assertEqual(paired_exit(x, k).clock, k+1)
            self.assertEqual(paired_exit(x, k+1).clock, 1)

    def test_domain(self):
        for x, m in [((2, 0), 1), ((3, 0, 0), 2), ((2, 0), 2)]:
            with self.assertRaises(ValueError):
                paired_exit(x, m)
