"""Cross-check certificates for periods across a moving wall."""

import unittest
from math import comb

from pruned_forest import positions
from rank_wall import certificate, cut, step
from snaperz import states, sweep
from test_rank_repeat import example


def particles(x):
    return [i for i, a in enumerate(x) for _ in range(a)]


class WallTests(unittest.TestCase):
    def test_both_walls(self):
        for n in range(3, 10):
            for x in states(n):
                y = sweep(x)
                paths = dict(enumerate(zip(particles(x), particles(y)), 1))
                for j in range(2, n):
                    for side in (-1, 1):
                        (old, new), (wall,) = cut(paths, j, side)
                        self.assertEqual(step(old, wall, side), new)

    def test_silent_cycle(self):
        paths = example(18*32)
        for side, start in [(-1, 4), (1, 10)]:
            cert = certificate(paths, 23, 6, side)
            self.assertEqual(cert.ambiguous, (start, start+1))
            self.assertEqual(cert.decreasing, (start+2,))
            self.assertEqual(cert.retained, tuple(range(start, start+3)))
            self.assertEqual(cert.deviations, 1)
            rows, _ = cut(paths, 23, side)
            for phase in range(6):
                samples = rows[phase::6]
                choices = {tuple(x[i] for i in cert.retained) for x in samples}
                self.assertEqual(len(choices), 3)
                self.assertEqual(samples[3:], samples[:-3])

    def check_run(self, paths, j, d, side):
        rows, _ = cut(paths, j, side)
        cert = certificate(paths, j, d, side)
        grid = rows[cert.phase::d]
        choices = {tuple(x[i] for i in cert.retained) for x in grid}
        self.assertLessEqual(len(choices), cert.choices)
        r = len(cert.retained)
        self.assertLessEqual(cert.choices, comb(sum(rows[0])+r, r))
        self.assertTrue(any(rows[q*d:] == rows[:-q*d]
                            for q in range(1, cert.multiplier+1)))
        if len(set(grid)) < len(grid):
            self.assertEqual(len(choices), len(set(grid)))
            self.assertTrue(any(rows[q*d:] == rows[:-q*d]
                                for q in range(1, len(choices)+1)))

    def test_packed(self):
        for n in range(3, 12):
            paths = positions(n)
            for j in range(2, n):
                y = paths[j]
                for d in range(1, 7):
                    first = 0
                    for t in range(d, len(y)+1):
                        if t < len(y) and y[t] == y[t-d]:
                            continue
                        if t-first > 2*d:
                            part = {i: p[first:t] for i, p in paths.items()}
                            for side in (-1, 1):
                                self.check_run(part, j, d, side)
                        first = t-d+1

    def test_domain(self):
        paths = example(36)
        for j, d, side in [(1, 6, 1), (23, 1, 1), (23, 0, 1), (23, 6, 0)]:
            with self.assertRaises(ValueError):
                certificate(paths, j, d, side)
        for row, b, side in [((0, 1), 0, -1), ((1, 0), 1, 1), ((0, 0), 2, 1)]:
            with self.assertRaises(ValueError):
                step(row, b, side)


if __name__ == "__main__":
    unittest.main()
