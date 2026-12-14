"""Certificates for support-constant.md."""

from itertools import accumulate
from math import lcm
import unittest

from defect_front import front
from snaperz import sweep
from support_constant import decode, state
from test_rank_alignment_orbits import PAD6, PAD8
from test_support_repeat import consistent, decode_pieces, lap, records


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

    def test_unit_gaps(self):
        seen = set()
        for n in range(3, 21):
            rows = [x + (0, 0) for x in lap(n)]
            for i in range(1, n):
                t = 0
                actual = []
                previous = None
                for (z, m), b, many, u, w, right in records(rows, i):
                    t += z
                    a = m-b
                    h = rows[t][i]
                    actual.append((a, h))
                    if m <= 4 and many and previous is not None:
                        old_m, old_b, old_h, old_many = previous
                        if not old_many:
                            self.assertGreaterEqual(old_b-old_h, old_m-2)
                    previous = m, b, h, many
                    if z == 1 and (a <= 1 or (a == 3 and b == 1)):
                        current = state(*rows[t-1][i+1:i+3])
                        after = state(*rows[(t+m) % len(rows)][i+1:i+3])
                        self.assertEqual(decode(current, a, h), (many, after))
                        if m == 4 and b == 1:
                            seen.add(right)
                    t += m
                # Reflection swaps b with h and preserves a.
                mirror = [(m-b, b) for (_, m), b, *_ in records(rows, i)]
                self.assertEqual(actual, mirror[::-1])
        self.assertIn((1, 0, 1, 0), seen)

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
