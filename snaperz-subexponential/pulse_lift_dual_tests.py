import itertools
import unittest

import snaperz
from pulse_lift_basins import clamp, packing_time
from pulse_lift_clock import root_erasure
from pulse_lift_dual import count, dual, jump, jumps, packing_jump
from pulse_lift_extension import sweep, words
from pulse_lift_jumps import Jump, Work, lap
from pulse_lift_reverse import distance, retract


def hits(x, k, step, q):
    times = [None]*(q+1)
    seen = set()
    while x not in seen:
        for i in range(x[-1], q+1):
            if times[i] is None:
                times[i] = len(seen)
        seen.add(x)
        x = step(x, k)
    return times


def ordinary(x, k, t):
    visits = 0
    for _ in range(t):
        x = sweep(x, k)
        visits += x[-1] == sum(k)
    return Jump(x, t, visits)


class DualTests(unittest.TestCase):
    def test_intertwining(self):
        for n in range(7):
            k = (2,)*n
            for x in words(k):
                y = dual(x)
                self.assertEqual(len(y), n+1)
                self.assertEqual(tuple(sorted(y)), y)
                z = retract(x, k)
                self.assertEqual(dual(z), y if z[-1] < x[-1] else clamp(y, k))

    def test_levels_including_infinite_waits(self):
        for n in range(6):
            k = (2,)*n
            for x in words(k):
                q = x[-1]
                times = hits(x, k, retract, q)
                expected = [t+i-q if t is not None else None
                            for i, t in enumerate(times)]
                self.assertEqual(hits(dual(x), k, clamp, q), expected)

    def test_packed_reflection(self):
        for n in range(12):
            k = (2,)*n
            rows = [(0,)*(n+1)]
            while (x := sweep(rows[-1], k)) != rows[0]:
                rows.append(x)
            for t, x in enumerate(rows):
                self.assertEqual(dual(x), rows[(x[-1]-t) % len(rows)])
                work = Work()
                length = 1+distance(rows[-t-1], k)
                self.assertEqual(jump(x, work=work), ordinary(x, k, length))
                self.assertLessEqual(work.full, 3*n+1)
                self.assertLessEqual(work.waits, n)
                self.assertLessEqual(t+length, len(rows))

    def test_descending_queries(self):
        for k in (*itertools.product((1, 2, 3), repeat=3), (2,)*5):
            for x in words(k):
                t = packing_time(x, k)
                if t is None:
                    with self.assertRaises(ValueError):
                        packing_jump(x, k)
                else:
                    work = Work()
                    result = packing_jump(x, k, work=work)
                    self.assertEqual(result, ordinary(x, k, t))
                    self.assertLessEqual(work.full, len(k))
                    self.assertLessEqual(work.waits, work.full)
                    self.assertLess(work.max_width, len(x))

    def test_laps(self):
        for n in range(2, 37, 2):
            reference = snaperz.reference_count(n)
            erasure = root_erasure(n).times[-1]
            increasing = lap((2,)*(n//2-1))
            for reuse in (False, True):
                work = Work()
                edges = list(jumps(n, reuse, work))
                self.assertEqual(len(edges), increasing.jumps)
                self.assertEqual(sum(e.terminals for e in edges), increasing.terminals)
                self.assertEqual(work.full+work.prefix+work.cached, increasing.steps)
                self.assertEqual(2*edges[0].steps, erasure)
                if n >= 18:
                    self.assertGreaterEqual(2*min(e.steps for e in edges), 468)
                answer = count(n, reuse)
                self.assertEqual(answer['erasure'], erasure)
                self.assertEqual(answer['excess'], 2*sum(e.steps for e in edges[1:]))
                for key in ('period', 'epsilon', 'pulses'):
                    self.assertEqual(answer[key], reference[key])

    def test_input(self):
        for n in (False, 0, 7, -4):
            with self.assertRaises(ValueError):
                count(n)


if __name__ == '__main__':
    unittest.main()
