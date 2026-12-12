import unittest
from itertools import product

from binary_mass_retiming import retiming_word_fast
from orbit_method_mass import complete, find_lap, passage, reflected
from snaperz import sweep


def compositions(m):
    if m == 1:
        yield (1,)
        return
    for bits in product(range(2), repeat=m-2):
        cuts = (0, 1) + tuple(i + 2 for i, b in enumerate(bits) if b) + (m,)
        yield tuple(b - a for a, b in zip(cuts, cuts[1:]))


class MassTest(unittest.TestCase):
    def test_passages(self):
        for m in range(1, 10):
            for q in compositions(m):
                self.assertEqual(reflected(reflected(q)), q)
                self.assertEqual(sum(reflected(q)), m)
                p = passage(q)
                for mass in (p.threshold, p.marker_time + 1, p.marker_time + 6):
                    x = complete(q, mass)
                    start = complete((1,) * len(q), mass)
                    for t in range(1, p.duration(mass) + 1):
                        x = sweep(x)
                        if t == p.marker_time:
                            self.assertEqual(x, retiming_word_fast(complete(p.partner, mass)))
                        if t < p.duration(mass):
                            self.assertNotEqual(x, start)
                    self.assertEqual(x, complete(p.target, mass))

    def test_affine_laps(self):
        for width in list(range(2, 12)) + [13, 14, 17, 18, 19]:
            lap = find_lap(width, 14)
            self.assertIsNotNone(lap)
            for m in (lap.threshold, lap.threshold + 7):
                x = root = (m,) + (0,) * (width - 1)
                period = lap.period(m)
                for t in range(period):
                    if t < 10 or t % 41 == 0:
                        self.assertEqual(lap.root_state(m, t), x)
                    if 2*t == period:
                        self.assertEqual(lap.midpoint(m), x[-1])
                    if t:
                        self.assertNotEqual(x, root)
                    x = sweep(x)
                self.assertEqual(x, root)
            big = 10**400 + 29
            p = lap.period(big)
            self.assertEqual(lap.root_state(big, p), (big,) + (0,) * (width - 1))
            self.assertEqual(lap.root_state(big, p - 1), (1, big-1) + (0,) * (width - 2))
            self.assertEqual(lap.root_state(big, big-1), (1,) * (width-1) + (big-width+1,))

    def test_guards(self):
        self.assertIsNone(find_lap(12, 9))
        with self.assertRaises(ValueError):
            passage((1, 1)).duration(2)
        with self.assertRaises(ValueError):
            complete((1, 3), 4)
        with self.assertRaises(ValueError):
            reflected((2, 2))
        with self.assertRaises(ValueError):
            find_lap(2, -1)

    def test_affine_parameters(self):
        for width in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 17, 18, 19):
            lap = find_lap(width, 14)
            self.assertEqual(lap.slope, len(lap.steps))
            self.assertEqual(lap.period(1000), sum(p.duration(1000) for p in lap.steps))

    def test_diagonal(self):
        for w, expected in ((2, 2), (3, 5), (4, 6), (5, 13), (9, 31), (17, 467)):
            lap = find_lap(w, 1)
            self.assertEqual(lap.threshold, w)
            self.assertEqual(lap.period(w), expected)


if __name__ == "__main__":
    unittest.main()
