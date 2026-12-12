import math
import unittest

from fuss_sweep import count, inverse, pulses, sweep, words
from pulse_extension import step
from snaperz import reference_count
from transposed_caps import opposite_inverse


def occupancies(w):
    return tuple(w.count(j) for j in range(len(w)))


class FussTests(unittest.TestCase):
    def test_inversion_and_equinumeration(self):
        for k, last in [(1, 10), (2, 7), (3, 6), (4, 6), (8, 5)]:
            for m in range(1, last+1):
                size = 0
                for w in words(m, k):
                    y = sweep(w, k)
                    self.assertTrue(all(0 <= y[i-1] <= y[i] <= k*i for i in range(1, m)))
                    self.assertEqual(inverse(y, k), w)
                    size += 1
                self.assertEqual(size, math.comb((k+1)*m, m)//(k*m+1))

    def test_opposite(self):
        for m in range(1, 11):
            for w in words(m, 1):
                self.assertEqual(opposite_inverse(occupancies(sweep(w, 1))), occupancies(w))

    def test_tilt(self):
        for m in range(1, 8):
            for w in words(m, 2):
                self.assertEqual(step(pulses(w, 2)), pulses(sweep(w, 2), 2))

    def test_packed(self):
        for k in range(1, 9):
            for m in range(1, 32):
                w = (0,)*m
                for i in range(m-1):
                    w = sweep(w, k)
                self.assertEqual(pulses(w, k), tuple(range(m)))

    def test_counts(self):
        for n in range(1, 41):
            ref = reference_count(n)
            self.assertEqual(count(n, paired=False), ref)
            self.assertEqual(count(n), ref)
        for n in (False, 0, -1):
            with self.assertRaises(ValueError):
                count(n)
