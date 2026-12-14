"""Packed source reflection and orientation of the native feedback program."""

from itertools import pairwise, product
import unittest

from crossing_duality import retiming_word
from frontier_native import EXCHANGE, SWAP, XOR
from local_history import inverse
from rank_source_reflection import partner_opening
from snaperz import sweep


def lap(n):
    rows = [(n,) + (0,) * (n - 1)]
    while (x := inverse(rows[-1])) != rows[0]:
        rows.append(x)
    return rows


def sources(rows, i):
    start = None
    for t, x in enumerate(rows + rows[:1]):
        if not x[i - 1] and x[i]:
            if start is None:
                start = t
        elif start is not None:
            yield start, t
            start = None


def context(rows, i, start, stop):
    for t in range(start, stop):
        x = rows[t % len(rows)]
        yield x[i - 1], int(x[i] > 0)


class SourceReflectionTests(unittest.TestCase):
    def test_packed(self):
        for n in range(2, 20):
            rows = lap(n)
            p = len(rows)
            for i in range(1, n):
                intervals = set(sources(rows, i))
                fixed = 0
                for a, c in intervals:
                    mass = sum(rows[a][:i])
                    origin = p + mass - n + 1
                    b, d = origin - c, origin - a
                    self.assertIn((b, d), intervals)
                    self.assertEqual(sum(rows[b][:i]), mass)
                    fixed += (a == b)
                    self.assertEqual(rows[b][i:], retiming_word(rows[c % p][i:]))
                    for t in range(a, c):
                        u = origin - 1 - t
                        self.assertEqual(rows[u][i:], sweep(retiming_word(rows[t][i:])))
                        self.assertEqual((rows[u] + (0,))[i + 1] == 0,
                                         (rows[t] + (0,))[i + 1] == 0)
                    for radius in {1, n, 2 * n + 1}:
                        closing = context(rows, i, c, c + radius + n)
                        self.assertEqual(partner_opening(closing, radius),
                                         tuple(context(rows, i, b - radius, b)))
                self.assertLessEqual(fixed, 1)

    def test_delay_orientation(self):
        pairs = set()
        for left, right in product((SWAP, XOR, EXCHANGE), repeat=2):
            delays = left[1:-1] + (left[-1] + right[0],) + right[1:-1]
            pairs.update(pairwise(delays))
        self.assertEqual(len(pairs), 31)
        self.assertTrue(pairs.isdisjoint((v, u) for u, v in pairs))


if __name__ == "__main__":
    unittest.main()
