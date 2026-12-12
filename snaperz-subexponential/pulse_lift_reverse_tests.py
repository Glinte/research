import itertools
import unittest

from pulse_lift_basins import clamp, label
from pulse_lift_clock import root_erasure
from pulse_lift_extension import sweep, words
from pulse_lift_reverse import distance, ramp_drops, reflected, retract, root_times, witness


def choices():
    for k in itertools.product((1, 2, 3), repeat=3):
        if all(a == 1 or b > 1 for a, b in zip(k, k[1:])):
            yield k


class ReverseTests(unittest.TestCase):
    def test_schedule_minima(self):
        for k in choices():
            parents = {x: set() for x in words(k)}
            for y in parents:
                for f in (clamp, sweep):
                    parents[f(y, k)].add(y)
            for x in parents:
                reach = {x}
                minimum = x
                for _ in range(10):
                    reach = set.union(*(parents[y] for y in reach))
                    minimum = retract(minimum, k)
                    self.assertIn(minimum, reach)
                    self.assertEqual(minimum, tuple(map(min, zip(*reach))))

    def test_distances(self):
        for k in (*choices(), (1,)*7, (2,)*5):
            root = (0,)*(len(k)+1)
            dist = {root: 0}
            queue = [root]
            for x in queue:
                for f in (clamp, sweep):
                    z = f(x, k)
                    if z not in dist:
                        dist[z] = dist[x]+1
                        queue.append(z)
            for x in words(k):
                self.assertEqual(distance(x, k), dist.get(x))
                self.assertEqual(label(x, k) is None, x in dist)

    def test_ordinary_extensions(self):
        t = 16
        for k in choices():
            for y in words(k):
                x, ext = witness(y, k, t)
                backward = [y]
                forward = [x[:len(y)]]
                for _ in range(t):
                    backward.append(retract(backward[-1], k))
                    x = sweep(x, ext)
                    forward.append(x[:len(y)])
                self.assertEqual(forward, list(reversed(backward)))

    def test_unit_threshold_after_larger(self):
        k = (1, 2, 1)
        x = (0, 0, 3, 4)
        y = clamp(x, k)
        for _ in range(7):
            x = retract(x, k)
            y = retract(y, k)
        self.assertEqual(x, (0, 0, 1, 3))
        self.assertEqual(retract(y, k), (0, 1, 1, 1))
        with self.assertRaises(ValueError):
            distance(x, k)

    def test_ramp(self):
        for n in range(1, 38):
            g = ramp_drops(n)
            self.assertEqual(g, ramp_drops(n, folded=False))
            self.assertEqual(g[-1] if g else 0,
                             distance(tuple(range(n)), (1,)*(n-1)))
            self.assertEqual(root_times(n), root_erasure(n).times)

    def test_reflection(self):
        for m in range(1, 6):
            k = (2,)*(m-1)
            for y in words(k):
                t = y[-1]-m+1
                self.assertEqual(reflected(y, t+1), clamp(reflected(y, t), k))
        for m in range(1, 18):
            y = tuple(range(0, 2*m, 2))
            z = tuple(range(m))+(2*m,)
            for t in range(-1, 3*m):
                self.assertEqual(reflected(y, t), z[:-1])
                z = clamp(z, (2,)*m)


if __name__ == '__main__':
    unittest.main()
