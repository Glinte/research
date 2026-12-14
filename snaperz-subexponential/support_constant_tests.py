"""Certificates for support-constant.md."""

from itertools import accumulate
from math import lcm
import unittest

from defect_front import front
from snaperz import sweep
from test_rank_alignment_orbits import PAD6, PAD8
from test_support_repeat import consistent, decode_pieces, records


BLOCK = (1, 3, 0, 0, 3, 5, 0, 2, 0, 6, 1, 3, 0, 0, 3, 3, 1, 1, 0, 4) + (0,)*16
A = ((1, 5), 2, 1, 0, 1, (0, 1, 1, 1, 0))
B = ((1, 5), 4, 0, 1, 1, (1, 1, 1, 1, 0))
C = ((1, 5), 2, 1, 1, 0, (1, 1, 0, 1, 0))
D = ((1, 5), 2, 0, 1, 1, (1, 1, 1, 1, 0))


class ConstantSupportTests(unittest.TestCase):
    def lap(self, x, p):
        self.assertEqual(len(x), sum(x))
        self.assertTrue(all(s >= i for i, s in enumerate(accumulate(x), 1)))
        self.assertEqual(x[0] % 2, 1)
        rows = []
        for _ in range(p):
            self.assertIsNone(front(x))
            self.assertEqual(x[len(BLOCK)-1], 0)
            rows.append(x)
            x = sweep(x)
        self.assertEqual(x, rows[0])
        self.assertEqual(len(set(rows)), p)
        self.assertEqual(max(map(max, rows)), 10)
        return rows[:1] + rows[:0:-1]

    def test_native_laps(self):
        for suffix, q in [((), 1), (PAD6, 6), (PAD8, 8)]:
            p = lcm(36, q)
            rows = self.lap(BLOCK + suffix, p)
            letters = list(records(rows, 12))
            self.assertEqual(letters, [A, B, C, A, D, C]*(p//36))
            self.assertEqual(decode_pieces(letters), p//18)
            self.assertTrue(consistent(letters, 2))


if __name__ == "__main__":
    unittest.main()
