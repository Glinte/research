"""Verify inverse support queries on both sides of moving walls."""

from math import log2
import unittest

from arithmetic_return_family import inverse_sweep
from rank_wall_support import decode, profile
from snaperz import states
from test_rank_repeat import example


def particles(x):
    return [i for i, count in enumerate(x) for _ in range(count)]


class MovingSupportTests(unittest.TestCase):
    def test_decoding(self):
        for n in range(3, 9):
            for x in states(n):
                hist = [particles(x)]
                for _ in range(2*n):
                    x = inverse_sweep(x)
                    hist.append(particles(x))
                for j in range(1, n-1):
                    wall = [row[j] for row in hist]
                    for side in (-1, 1):
                        keep = slice(None, j) if side < 0 else slice(j+1, None)
                        m = len(hist[0][keep])
                        asked = []

                        def read(t, i):
                            asked.append((t, i))
                            return i in hist[t][keep]

                        result = decode(n, m, wall, side, read)
                        self.assertEqual(particles(result), hist[0][keep])
                        self.assertEqual(len(set(asked)), len(asked))
                        self.assertLessEqual(len(asked), n+m)
                        self.assertLessEqual(asked[-1][0], n+m)

    def test_profile(self):
        for side in (-1, 1):
            for phase in range(6):
                result = profile(example(18*32), 23, 6, side, phase)
                self.assertEqual(result.states, 3)
                self.assertGreaterEqual(result.bits_per_window, log2(result.states)-1)
                self.assertLessEqual(result.queries, 2*36*result.windows)
                self.assertGreater(result.errors, 0)
                self.assertLessEqual(result.bits_per_window, result.queries/result.windows)
                if phase == 0:
                    summary = ((87, 4930, 145, 4.5915) if side < 0 else
                               (88, 4107, 236, 7.1164))
                    self.assertEqual((result.windows, result.queries, result.errors,
                                      round(result.bits_per_window, 4)), summary)

    def test_domain(self):
        with self.assertRaises(ValueError):
            decode(4, 2, [0]*6, 1, None)
        with self.assertRaises(ValueError):
            profile(example(18), 23, 6, 1)
        with self.assertRaises(ValueError):
            profile(example(180), 23, 5, -1)


if __name__ == "__main__":
    unittest.main()
