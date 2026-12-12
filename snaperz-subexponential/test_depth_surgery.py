from itertools import accumulate
import unittest

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from depth_layers import capped_inverse
from depth_surgery import (after_excursion, head_reflection, uncorrected_wall,
                           wall_count, wall_entry)
from snaperz import reference_count, states, sweep
from unimodal_return_kernel import certify_kernel


def heights(x):
    return tuple(accumulate(a-1 for a in x[:-1]))


class SurgeryTests(unittest.TestCase):
    def test_reflection(self):
        for n in range(1, 11):
            for x in states(n):
                h = x[0]
                if not any(x[1:n-h+1]):
                    y = retiming_word(x)
                    for _ in range(h-1):
                        y = inverse_sweep(y)
                    self.assertEqual(y, head_reflection(x))
        with self.assertRaises(ValueError):
            head_reflection((1, 1))

    def test_reflected_entrances(self):
        for n in range(3, 31):
            x = (n,)+(0,)*(n-1)
            hits = []
            t = 0
            while True:
                r = n-x[0]
                if r and not any(x[1:r+1]) and head_reflection(x) == x:
                    hits.append((t, r))
                x = sweep(x)
                t += 1
                if x[0] == n:
                    break
            self.assertLessEqual(len(hits), 1)
            for phase, r in hits:
                self.assertEqual(2*phase, t+r)

    def test_entry_endpoints(self):
        for s in (2, 4, 8, 16):
            self.assertEqual(certify_kernel(s, 436)["status"], "certified")
        for s in (2, 4):
            for n in range(2*s, 11):
                k = n-1-s
                for x in states(n):
                    row = heights(x)
                    if max(row) > k:
                        continue
                    d = wall_entry(row, s)
                    if not d:
                        continue
                    v = 0
                    y, z = x, row
                    for j in range(2*d):
                        v += y[-1]
                        y = inverse_sweep(y)
                        if j < d:
                            z = capped_inverse(z, k)
                        if j < 2*d-1:
                            self.assertGreater(max(heights(y)), k)
                    self.assertEqual(after_excursion(row, s, d), (heights(y), v))
                    if d == s or (s == 4 and d == 2):
                        self.assertEqual(z, heights(y))

    def test_periods(self):
        for n in range(4, 33):
            ref = reference_count(n)
            for s in (2, 4, 8, 16):
                if n < 2*s:
                    continue
                self.assertEqual(wall_count(n, s), ref)
                if s == 2 or (s == 4 and n % 2 == 0):
                    result = uncorrected_wall(n, s)
                    for key in ref:
                        self.assertEqual(result[key], ref[key])
                    if s == 2 and n % 2 == 0:
                        self.assertFalse(result["exception"])

    def test_exceptions(self):
        self.assertEqual(uncorrected_wall(5, 2)["capped_period"], 10)
        self.assertEqual(uncorrected_wall(14, 4)["capped_period"], 192)
        self.assertEqual(uncorrected_wall(16, 4)["capped_period"], 460)
        self.assertEqual(uncorrected_wall(20, 4)["capped_period"], 466)
        with self.assertRaises(ValueError):
            uncorrected_wall(13, 4)
        with self.assertRaises(ValueError):
            wall_count(12, 8)
