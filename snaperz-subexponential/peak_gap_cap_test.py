"""Run with python -m unittest peak_gap_cap_test."""

from unittest import TestCase

from facilitated_sweep import gaps
from peak_gap_cap import (GapReturn, bounded_step, cap_return, short_tail_lap,
                          wall_match)
from peak_gap_match import incoming, match
from peak_gap_portal_test import orbit
from snaperz import states, sweep


class CapTest(TestCase):
    def test_wall_factorization(self):
        for d in range(2, 10):
            for y in states(d):
                if incoming(y):
                    self.assertEqual(wall_match(y), match(y))

    def test_crossings(self):
        longest = interior = 0
        for n in range(2, 10):
            for x in states(n):
                for i, g in enumerate(gaps(x)[:-1], 1):
                    for bound in {max(1, g), g+1}:
                        v = cap_return(x, i, bound)
                        t = b = peak = 0
                        y = x
                        while True:
                            t += 1
                            b += y[-1]
                            peak = max(peak, gaps(y)[i-1])
                            y = sweep(y)
                            if gaps(y)[i-1] <= bound:
                                break
                        self.assertEqual(v, GapReturn(y, t, b, peak))
                        longest = max(longest, t)
                        interior += t > 1 and i < n-1
        self.assertGreater(longest, 10)
        self.assertGreater(interior, 10)

    def test_top_surgery(self):
        for n in range(4, 10):
            for x in states(n):
                for i in range(3, n):
                    if gaps(x)[i-1] == i:
                        continue
                    v = cap_return(x, i, i-1)
                    y = bounded_step(x, i, i-1)
                    if x[:i] == (1, i-1) + (0,) * (i-2):
                        self.assertEqual(v.steps, 2)
                        self.assertEqual(v.target, y[:i] + sweep(y[i:]))
                    else:
                        self.assertEqual(v.steps, 1)
                        self.assertEqual(v.target, y)

    def test_last_two(self):
        for n in range(4, 27):
            rows = list(orbit(n, n))
            for i in range(max(n-2, 3), n):
                tails = [x[i:] for x in rows if x[0] == i and not any(x[1:i])]
                self.assertLessEqual(len(tails), 1)
                result = short_tail_lap(n, i)
                self.assertEqual(result, (len(rows), sum(x[-1] for x in rows),
                                          tails[0] if tails else ()))
