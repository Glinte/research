import unittest

from signed_packets import coordinate, period, state, width, witness
from snaperz import sweep


class SignedTests(unittest.TestCase):
    def test_exact_orbits(self):
        for k in range(41):
            for sign in (-1, 1):
                start = x = state(k, sign)
                self.assertEqual(len(x), width(k, sign))
                self.assertEqual(sum(x) - len(x), k + (sign > 0))
                seen = set()
                for t in range(period(k, sign)):
                    self.assertNotIn(x, seen)
                    seen.add(x)
                    self.assertEqual(x[-1], 0)
                    self.assertEqual(x, state(k, sign, t))
                    x = sweep(x)
                self.assertEqual(x, start)
                self.assertTrue(all(any(x[i] for x in seen) for i in range(len(x) - 1)))

    def test_witness(self):
        for d in range(4, 201):
            x = start = witness(d)
            self.assertGreater(sum(x), len(x))
            for _ in range(d):
                self.assertEqual(x[-1], 0)
                x = sweep(x)
            self.assertEqual(x, start)

    def test_large(self):
        k = 10 ** 200
        for sign in (-1, 1):
            t = period(k, sign) * (1 << 500)
            self.assertEqual(coordinate(k, sign, t, 0), 4 + sign)
            self.assertEqual(coordinate(k, sign, t - 1, 0), 1)
            self.assertEqual(coordinate(k, sign, t - 1, 1), 3 + sign)
        with self.assertRaises(ValueError):
            witness(3)


if __name__ == '__main__':
    unittest.main()
