"""Run with python -m unittest peak_gap_four_test."""

from random import Random
from unittest import TestCase

from peak_gap_four import Four, Passage


class FourTest(TestCase):
    def test_interior_and_exterior(self):
        for d, q in [(2, 4), (3, 5), (7, 5), (15, 15), (31, 435), (71, 4)]:
            f = Four(d, q)
            n = d+q
            for a in range(n, n+4):
                x = (a, n, n, n)
                self.assertEqual(f.step(x), f.direct(x))
            for i, low in [(1, 0), (2, 0), (3, d+2)]:
                for s in range(low, n):
                    for z in [(n+2,)*4, (7*n, 13*n, 20*n, 8*n)]:
                        x = z[:i] + (s,) + z[i+1:]
                        self.assertEqual(f.step(x), f.direct(x))
                        self.assertLess(min(f.step(x)), n)

    def test_translations(self):
        for d, q in [(2, 4), (3, 5), (7, 5), (15, 15), (31, 435), (71, 4)]:
            f = Four(d, q)
            n = d+q
            for i, low in [(1, 0), (2, 0), (3, d+2)]:
                for s in range(low, n):
                    z = 20*n, 31*n, 42*n, 53*n
                    x = z[:i] + (s,) + z[i+1:]
                    t = f.lap_length(x)
                    y = x
                    clock = []
                    for _ in range(2):
                        elapsed = 0
                        for _ in range(t):
                            self.assertFalse(f.core(y))
                            elapsed += y[0]+1
                            y = f.step(y)
                        clock.append(elapsed)
                    self.assertEqual(clock[0], clock[1])
                    shift = 2*{3: d+1, 6: n+d+1, 12: 0}[t]
                    self.assertEqual(sorted(a-b for a, b in zip(y, x)),
                                     [-shift, 0, 0, shift])

    def test_first_core(self):
        rng = Random(541)
        longest = 0
        for d, q in [(2, 4), (3, 8), (7, 5), (15, 15), (31, 435)]:
            f = Four(d, q)
            for _ in range(400):
                i, j = rng.sample(range(4), 2)
                v = [rng.randrange(f.n+2, f.n*30) for _ in range(4)]
                v[i] = rng.randrange(f.n+2)
                v[j] = rng.randrange(f.n)
                v = tuple(max(a, b) for a, b in zip(v, (f.n+2, 0, 0, d+2)))
                if not f.core(v):
                    continue
                y = v
                steps = clock = 0
                while True:
                    steps += 1
                    clock += y[0]+1
                    y = f.direct(y)
                    if f.core(y):
                        break
                self.assertEqual(f.first_core(v), Passage(y, clock, steps))
                longest = max(longest, steps)
        self.assertGreater(longest, 50)
