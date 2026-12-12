from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from clock_lift_positive import _step, logstar, slack
from clock_lift_pressure import WINDOW
from eroding_prefix import ErasureClassifier
from queue_cycles import cycles, drive
from reverse_erasure import dual
from snaperz import states, sweep


class ClockLiftPositiveTests(unittest.TestCase):
    def test_short_pressure(self):
        zeros = min(8-sum(drive((1,)*8, a)) for a in product(range(2), repeat=8))
        self.assertEqual(zeros, 2)
        (words, _), = cycles((1,), 32)
        self.assertEqual(len(words), 16)
        self.assertEqual(max(map(sum, words)), 15)

    def test_reflection(self):
        c = ErasureClassifier()
        for m in range(1, 10):
            for x in states(m):
                k = next((i for i, a in enumerate(x) if not a), m)
                core, t = c.classify(x)
                e = dual(x)
                z = e
                for _ in range(m):
                    z = sweep(z)
                self.assertEqual(z[0], k)
                if core:
                    continue
                self.assertGreaterEqual(t, k+slack(k))
                j, paid = m, 0
                while e:
                    if e[-1]:
                        if j < k:
                            barrier, r = c.classify(e)
                            self.assertFalse(barrier)
                            self.assertLessEqual(r, m+paid)
                        e = e[:-1]
                        j -= 1
                    else:
                        e = inverse_sweep(e)
                        paid += 1
                self.assertEqual(paid, t-m)

    def test_growth(self):
        u = 1
        for d in range(3):
            u = _step(u, 1 << 60)
            self.assertEqual(slack(u-d-1), d)
            self.assertEqual(slack(u-d), d+1)
        self.assertEqual(u, WINDOW+521)
        self.assertEqual(slack(1 << 200000), 3)
        for k in (1, 2, 8, 9, 521, WINDOW+1000, *(1 << i for i in range(500))):
            self.assertGreaterEqual(slack(k), logstar(k+25)-5)

    def test_validation(self):
        for fn in (slack, logstar):
            for n in (False, 0, -3, 0.5):
                with self.assertRaises(ValueError):
                    fn(n)


if __name__ == "__main__":
    unittest.main()
