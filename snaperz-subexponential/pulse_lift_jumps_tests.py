import itertools
import unittest

import snaperz
from pulse_lift_basins import label
from pulse_lift_extension import sweep, words
from pulse_lift_jumps import Jump, Work, blocks, count, jump, lap
from pulse_lift_reverse import distance


def profile(m):
    for k in itertools.product((1, 2, 3), repeat=m-1):
        if all(a == 1 or b > 1 for a, b in zip(k, k[1:])):
            yield k


def first_crossing(x, k, dist):
    t = v = 0
    while True:
        x = sweep(x, k)
        t += 1
        v += x[-1] == sum(k)
        if dist[x] < t:
            return Jump(x, t, v)


class JumpTests(unittest.TestCase):
    def test_blocks(self):
        for k in itertools.product((1, 2), repeat=3):
            for x in words(k):
                for i in range(len(x)):
                    y = x[i:]
                    h = k[i:]
                    parts = list(blocks(y, h))
                    for _ in range(12):
                        # First rank is fixed. Keep the final wall far away.
                        y = (y[0],)+tuple(y[0]+a for a in sweep(
                            tuple(a-y[0] for a in y), h, 100)[1:])
                        parts = [(d, sweep(z, r), r) for d, z, r in parts]
                        self.assertEqual(y, tuple(d+a for d, z, r in parts for a in z))

    def test_crossings(self):
        for k in (*profile(4), (1,)*7, (2,)*5):
            dist = {x: distance(x, k) for x in words(k) if label(x, k) is None}
            for x in dist:
                cost = Work()
                edge = jump(x, k, work=cost)
                self.assertEqual(edge, first_crossing(x, k, dist))
                self.assertEqual(cost.full+cost.prefix, edge.steps)
                self.assertLess(cost.max_width, len(x))
                stages = len(k) if set(k) == {1} else sum(sum(k[:i+1]) for i in range(len(k)))
                self.assertLessEqual(cost.full, len(x)+stages)
                self.assertLessEqual(cost.waits, stages)

    def test_laps(self):
        for k in (*profile(4), (1,)*15, (2,)*7, (1, 2, 2, 3, 3, 2)):
            x = (0,)*(len(k)+1)
            t = v = 0
            while True:
                x = sweep(x, k)
                t += 1
                v += x[-1] == sum(k)
                if x[-1] == 0:
                    break
            for reuse in (False, True):
                result = lap(k, reuse)
                self.assertEqual((result.steps, result.terminals), (t, v))
                work = result.work
                self.assertEqual(work.full+work.prefix+work.cached, t)
                if not reuse:
                    self.assertEqual(work.cached, 0)

    def test_counts(self):
        for n in range(1, 35):
            root = snaperz.reference_count(n)
            expected = {key: root[key] for key in ('period', 'epsilon', 'pulses')}
            self.assertEqual(count(n), expected)
            if n % 2 == 0:
                self.assertEqual(count(n, paired=True), expected)
                a = lap((1,)*(n-1))
                b = lap((2,)*(n//2-1))
                self.assertEqual(a.jumps, b.jumps)

    def test_validation(self):
        for n, paired in [(0, False), (1, True), (True, False)]:
            with self.assertRaises(ValueError):
                count(n, paired)
        with self.assertRaises(ValueError):
            lap((2, 1))


if __name__ == '__main__':
    unittest.main()
