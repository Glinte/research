"""Check arithmetic turns, every small first return and both counts."""

import unittest

from carry_return_openings import length, scan
from carry_return_turn import (KERNELS, count, drain, expand, marker, step, turn,
                               undrain)
from carry_return_values import packed
from snaperz import states


class TurnTests(unittest.TestCase):
    def test_kernels(self):
        for r, ticks in KERNELS.items():
            u = (1,)*r
            for _ in range(ticks-1):
                u = scan(u)
                self.assertEqual(u[-1], 0)
            self.assertEqual(u, marker(r))
            self.assertEqual(scan(u)[-1], 1)

    def test_drains(self):
        for n in range(1, 9):
            for x in states(n):
                y, _ = drain(x)
                self.assertEqual(y[0], length(x))
                self.assertEqual(undrain(y), x)

    def replay(self, row, r, result):
        out, t, hits = result
        self.assertGreater(t, 0)
        for j in range(t):
            if j:
                self.assertFalse(row[0] > r and not any(row[1:r+1]))
            hits -= row[-1]
            row = scan(row)
        self.assertEqual(hits, 0)
        self.assertEqual(row, expand(out, r))

    def test_turns(self):
        for r in range(1, 24):
            u = marker(r)
            for n in range(1, 6):
                for x in states(n):
                    self.replay(u+x, r, turn(x, r))

    def test_first_returns(self):
        for r in (*range(1, 9), 16):
            for n in range(1, 6):
                for x in states(n):
                    self.replay(expand(x, r), r, step(x, r))

    def test_counts(self):
        for n in range(2, 26):
            expected = packed(n)
            for r in KERNELS:
                if r < n:
                    self.assertEqual(count(n, r), expected)


if __name__ == "__main__":
    unittest.main()
