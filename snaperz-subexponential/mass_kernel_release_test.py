import unittest
from itertools import product

from cyclic_fuss import lifts
from mass_kernel_release import certificate, high_bound


class ReleaseTests(unittest.TestCase):
    def test_certificates(self):
        cases = {
            (7, 0, 0): (1, 7, 1),
            (15, 1, 4): (15, 117, 4),
            (20, 2, 6): (117, 1251, 28),
            (28, 3, 0): (764, 9965, 0),
        }
        for args, expected in cases.items():
            groups, initial, survivors = certificate(*args)
            self.assertEqual((max(map(sum, groups)), sum(map(sum, groups)),
                              initial), expected)
            self.assertEqual(survivors, 0)
        self.assertNotEqual(certificate(6, 0)[-1], 0)
        self.assertNotEqual(certificate(14, 1, 4)[-1], 0)

    def test_profiles(self):
        for n in range(1, 9):
            for bits in product(range(2), repeat=n):
                if all(bits):
                    continue
                x = bits
                for t in range(1, 35):
                    options = lifts(x, 2)
                    x = options[t % len(options)]
                    run = best = 0
                    for a in x+x:
                        run = run+1 if a >= 2 else 0
                        best = max(best, run)
                    self.assertLessEqual(best, high_bound(t))

    def test_invalid(self):
        for args in ((1, 1), (3, -1), (2, 0, -1), (2.5, 0)):
            with self.assertRaises(ValueError):
                certificate(*args)


if __name__ == "__main__":
    unittest.main()
