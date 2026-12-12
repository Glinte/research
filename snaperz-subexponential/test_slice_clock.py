from itertools import combinations_with_replacement
import unittest

from crossing_duality import retiming_word
from defect_front import front
from prime_slices import step, unpack
from slice_clock import (audit, decode, drain_code, drain_time, dual_path,
                         dual_step, head, next_gap, predicted_release_times,
                         right, short_gap, unpath)
from snaperz import reference_count, states, sweep


class SliceClockTests(unittest.TestCase):
    def test_idle_code(self):
        for b in range(10):
            actual = set()
            for v in states(b):
                times = drain_code(v)
                self.assertEqual(times, predicted_release_times(v))
                self.assertEqual(times[-1] if b else 0, drain_time(v))
                self.assertEqual(decode(times), v)
                actual.add(times)
                p = dual_path(v)
                self.assertEqual(len(p), 2*b-head(v))
                self.assertEqual(unpath(head(v), p), v)
            for code in combinations_with_replacement(range(1, b+1), b):
                if code not in actual:
                    with self.assertRaises(ValueError):
                        decode(code)
        for t in ((2,), (2, 1), (0,), (-1,), (1, 3)):
            with self.assertRaises(ValueError):
                decode(t)

    def test_dual_walk(self):
        for h, p in ((-1, ()), (2, (-1,)), (0, (1, -1)), (1, (0,))):
            with self.assertRaises(ValueError):
                unpath(h, p)

    def test_step(self):
        for n in range(1, 10):
            for x in states(n):
                u, v = unpack(x)
                a, w = step(u, v)
                self.assertEqual(dual_step(u, retiming_word(v)),
                                 (a, retiming_word(w)))
                d = len(u) > len(a)
                r, y = right(v, d)
                self.assertEqual(w, y)
                self.assertEqual(r-d, len(a)-len(u))
                self.assertEqual(drain_time(y), len(y) if d else
                                 max(0, drain_time(v)-1))

    def test_gaps(self):
        for m in range(10):
            for u in states(m):
                a, g = next_gap(u)
                self.assertEqual(g.predicted(), g.ticks)
                self.assertEqual(short_gap(u), None if g.corrections else
                                 (a, g.ticks))
                x = u+(1,)
                for _ in range(g.ticks-1):
                    x = sweep(x)
                    self.assertFalse(x[-1])
                self.assertEqual(sweep(x), a+(1,))
                if g.descents:
                    r = next((i for i, b in enumerate(reversed(a)) if b != 1),
                             len(a))
                    self.assertEqual(g.final_rise, r)
                    self.assertEqual(not g.corrections, g.ticks == 2*r)

    def test_native(self):
        for n in range(2, 13, 2):
            for u in states(n-1):
                if front(u+(1,)) is not None:
                    continue
                _, g = next_gap(u)
                self.assertTrue(g.final_rise % 2)
                self.assertTrue(all(h % 2 == 0 for h, k in g.corrections))

    def test_summary(self):
        for n in range(1, 27):
            p, v, _, _ = audit(n)
            ref = reference_count(n)
            self.assertEqual(p, ref["period"])
            if n > 1:
                self.assertEqual(v % 2, ref["epsilon"])
