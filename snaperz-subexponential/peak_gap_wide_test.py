"""Run with python -m unittest peak_gap_wide_test."""

from random import Random
from unittest import TestCase

from peak_gap_observe import observed_wall
from peak_gap_wide import Segment, Wide, _add, wide_wall


def direct_outside(f, x):
    y = x
    weights = (0,)*5
    while True:
        step = f.direct(y)
        y = step.target
        weights = _add(weights, step.weights)
        if y == x or len(f.small(y)) >= 2:
            return Segment(y, weights, y == x)


class WideTest(TestCase):
    def test_interior_and_permutation(self):
        for s, d, q in [(4, 1, 0), (5, 2, 1), (6, 7, 5), (9, 15, 15), (5, 31, 435)]:
            f = Wide(s, d, q)
            t = f.threshold
            v = tuple(range(t, t+s))
            self.assertEqual(f.direct(v).target, v[-1:]+v[:-1])
            source = {(i, j) for i in range(s)
                      for j in range(f.offset[i]+(i == 0), t)}
            target = {f.rule(mode).symbol for mode in source}
            self.assertEqual(target, source)

    def test_outer_paths(self):
        rng = Random(501)
        closed = exited = 0
        for s, d, q in [(4, 1, 0), (4, 4, 3), (5, 7, 6), (6, 2, 4), (7, 7, 6)]:
            f = Wide(s, d, q)
            for _ in range(75):
                i = rng.randrange(s)
                a = rng.randrange(f.offset[i]+(i == 0), f.threshold)
                x = tuple(a if j == i else f.threshold+rng.randrange(35) for j in range(s))
                passage = f.outside(x)
                self.assertEqual(passage, direct_outside(f, x))
                closed += passage.closed
                exited += not passage.closed
        self.assertGreater(min(closed, exited), 5)

    def test_many_donors(self):
        for s in (5, 7, 9):
            f = Wide(s, 7, 6)
            y = (500, 2)+(500,)*(s-2)
            self.assertEqual(f.outside(y), direct_outside(f, y))
            huge = 10**80+1
            r = f.outside((huge, 2)+(huge,)*(s-2))
            self.assertGreater(r.weights[1], huge)
            self.assertEqual(sum(r.target), huge*(s-1)+2)
            self.assertGreaterEqual(len(f.small(r.target)), 2)

    def test_core_return(self):
        f = Wide(5, 7, 6)
        # Start from the first boundary reached after an exterior trip.
        x = f.encode((300, 2, 200, 190, 160))
        r = f.outside(x)
        self.assertFalse(r.closed)
        x = r.target
        for _ in range(100):
            y = f.direct(x)
            ref = y
            if len(f.small(y.target)) == 1:
                a = direct_outside(f, y.target)
                ref = Segment(a.target, _add(y.weights, a.weights))
            self.assertEqual(f.first(x), ref)
            x = ref.target

    def test_wall(self):
        for kernel, width in [(1, 5), (2, 6), (3, 7), (4, 8), (4, 12), (8, 12), (16, 20)]:
            for m in range(width, width+12):
                w, steps, calls = wide_wall(kernel, width, m)
                self.assertEqual(w, observed_wall(width, m))
                self.assertGreaterEqual(steps, calls)
