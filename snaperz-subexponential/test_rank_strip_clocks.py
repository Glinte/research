"""Cross-check the buffer period and two packed excursions."""

import unittest
from math import gcd, lcm, prod

from rank_cover import step
from rank_release_images import Lap
from rank_strip_clocks import assign, spectrum
from snaperz import states


class StripClocks(unittest.TestCase):
    def test_spectra(self):
        for n in range(1, 9):
            for x in states(n):
                first = tuple(i for i, size in enumerate(x) for _ in range(size))
                p, periods = spectrum(first)
                self.assertEqual(p, lcm(*periods.values()))
                for bound in (0, 2, 5, 11):
                    clock, q = assign(periods, bound)
                    self.assertEqual(prod(q.values()), p // gcd(p, clock))
                    self.assertEqual(lcm(*q.values()), prod(q.values()))
                    for e, value in q.items():
                        self.assertEqual(periods[e] % (value * gcd(periods[e], clock)), 0)

    def test_several_powers(self):
        p = {1: 2**6 * 5, 2: 2**4 * 3**5, 3: 3**2 * 5**2 * 11}
        self.assertEqual(assign(p, 6), (60, {1: 16, 2: 81, 3: 55}))

    def check_copies(self, n, a, b, z, size, starts, length):
        rows = Lap(n).rows
        for t in range(z, z + size):
            self.assertGreaterEqual(rows[t][b] - rows[t][b - 1], 2)
            if t > z:
                self.assertEqual(rows[t][b:], step(rows[t - 1][b:]))
        for s in starts:
            self.assertTrue(z < s < s + length < z + size)
            for t in (s - 1, s + length):
                self.assertLessEqual(rows[t][a] - rows[t][a - 1], 1)
        for i in range(length):
            aligned = [rows[s + i] for s in starts]
            self.assertTrue(all(x[a] - x[a - 1] >= 2 for x in aligned))
            self.assertEqual(len({x[:a] for x in aligned}), 1)
            self.assertEqual(len({x[a:b] for x in aligned}), len(starts))
        return rows, spectrum(rows[z][b:])

    def test_same_buffer(self):
        starts = (2376, 2846, 3314, 3784)
        rows, (p, periods) = self.check_copies(34, 16, 30, 2372, 1878, starts, 435)
        self.assertEqual(p, 2)
        self.assertEqual(assign(periods, 2), (2, {}))
        for i in range(435):
            self.assertEqual(len({rows[s + i][30:] for s in starts}), 1)

    def test_distinct_buffer(self):
        starts = (25957, 26027)
        rows, (p, periods) = self.check_copies(33, 12, 22, 25781, 428, starts, 17)
        self.assertEqual(p, 453)
        self.assertEqual(assign(periods, 2), (2, {23: 453}))
        self.assertEqual({s % 2 for s in starts}, {1})
        values = {22 in rows[s + 1] and 23 in rows[s + 1] for s in starts}
        self.assertEqual(len(values), 2)


if __name__ == "__main__":
    unittest.main()
