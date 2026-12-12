import unittest
from fractions import Fraction
from itertools import accumulate, product

from arithmetic_return_family import inverse_sweep
from clock_locality import (
    floor_full,
    floor_paired,
    paired,
    ramp,
    rejects_robust,
    tail,
)
from eroding_prefix import ErasureClassifier
from local_score_obstruction import sector
from snaperz import sweep


def cover(mask, d):
    count = 0
    while mask:
        mask >>= (mask & -mask).bit_length()+d-1
        count += 1
    return count


def check_dependencies(case, rows, steps, paired):
    n = len(rows[0])
    r = len(rows).bit_length()-1
    for t in range(steps+1):
        augmented = [tuple(zip(x, accumulate(x, initial=0))) for x in rows]
        for i in range(n):
            radius = set(range(i-t, i+t+1))
            possible = ({j//2-2 for j in radius} if paired
                        else set(range(i-t-2, i+t)))
            for j in range(r):
                if j not in possible:
                    for mask, a in enumerate(augmented):
                        case.assertEqual(a[i], augmented[mask ^ (1 << (r-1-j))][i])
        rows = [inverse_sweep(x) for x in rows]


class ClockLocalityTests(unittest.TestCase):
    def test_tail(self):
        for r in range(10):
            for d in range(1, 7):
                sizes = [cover(i, d) for i in range(1 << r)]
                for k in range(r+2):
                    self.assertEqual(tail(r, d, k),
                                     Fraction(sum(s > k for s in sizes), 1 << r))

    def test_ramps(self):
        for n in range(4, 13, 2):
            canonical = {(n,)+(0,)*(n-1)}
            x = sweep(next(iter(canonical)))
            while x not in canonical:
                canonical.add(x)
                x = sweep(x)
            used = set()
            for head in range(1, n-1):
                rows = [ramp(head, b) for b in product(range(2), repeat=n-head-1)]
                self.assertEqual(set(rows) & canonical, {rows[0]})
                self.assertEqual(len(set(rows)), len(rows))
                self.assertFalse(used.intersection(rows))
                used.update(rows)
                for k, row in enumerate(rows):
                    self.assertEqual(sector(row) is None, k > 0)
                    self.assertEqual(sum(row), n)
                    self.assertTrue(all(s >= i for i, s in enumerate(accumulate(row), 1)))
                check_dependencies(self, rows, 3, False)

    def test_erodible(self):
        classifier = ErasureClassifier()
        for n in range(6, 15, 2):
            for a in (0, 1):
                rows = [paired(a, b) for b in product(range(2), repeat=n//2-2)]
                for k, x in enumerate(rows):
                    self.assertEqual(classifier.classify(x)[0], 0)
                    self.assertEqual(sector(x) is not None, k == a*(len(rows)-1))
                check_dependencies(self, rows, 3, True)

    def test_bounds(self):
        for n in range(4, 46, 2):
            for t in range(5):
                for k in range(1, 9):
                    self.assertGreaterEqual(floor_full(n, k, t), n-3-(2*t+3)*k)
        self.assertTrue(rejects_robust(Fraction(7, 4)))
        self.assertFalse(rejects_robust(Fraction(17, 10)))
        self.assertTrue(rejects_robust(floor_paired(64, 6)))
        self.assertTrue(rejects_robust(floor_full(64, 12)))


if __name__ == "__main__":
    unittest.main()
