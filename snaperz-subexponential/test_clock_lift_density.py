import unittest

from clock_lift_density import delay, sum_bound, target
from clock_lift_growth import uniform_growth
from eroding_prefix import ErasureClassifier
from local_score_obstruction import sector
from queue_cycles import step
from snaperz import states


class ClockLiftDensityTests(unittest.TestCase):
    def test_strict_marginals(self):
        c = ErasureClassifier()
        for n in range(2, 13, 2):
            for x in states(n):
                if x[-1] != 1 or sector(x) != 0:
                    continue
                core, t = c.classify(x)
                if core:
                    continue
                u = x[:-1]
                s = c.classify(u)[1]
                if t == s:
                    continue
                self.assertGreater(t, s)
                q = (1,)
                for _ in range(s):
                    b, u = step(u, 0)
                    _, q = step(q, b)
                self.assertFalse(u)
                h = q[0]
                r = h+s-2*n+1
                self.assertGreaterEqual(r, 0)
                self.assertEqual(r % 2, 0)
                mass = 0
                for length, v in enumerate(q, 1):
                    mass += v
                    if mass == length:
                        break
                self.assertGreaterEqual(t+s, 4*(n-1)+2*r+length-h)

    def test_clocks(self):
        c = ErasureClassifier()
        total = hits = 0
        for n in range(1, 64):
            core, h = c.classify((1,)*n)
            self.assertFalse(core)
            total += h
            hits += h >= target(n)
            self.assertGreaterEqual(h, n+delay(n))
            self.assertGreaterEqual(4*total, 4*n*h-h*h+1)
            self.assertGreaterEqual(total, sum_bound(n))
            self.assertGreaterEqual(hits, n//4)

    def test_large_bounds(self):
        for m in (5377, 10752, 200000, 245000, *(2**i for i in range(14, 600))):
            self.assertIn(delay(m)-delay(m-1), (0, 1))
            self.assertLessEqual(m+delay(m), uniform_growth(m))
            extra = 2*(target(m)-2*m)+4
            self.assertLessEqual(extra, delay(m))
            self.assertLessEqual(extra, 487287+(m-5375).bit_length()-1)
            self.assertGreaterEqual(4*sum_bound(m), 3*m*m + m*delay(m) + 1)

    def test_validation(self):
        for fn in (delay, sum_bound, target):
            for n in (False, 0, -3):
                with self.assertRaises(ValueError):
                    fn(n)


if __name__ == "__main__":
    unittest.main()
