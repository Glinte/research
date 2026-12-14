"""Check activation codes against all small Catalan trajectories."""

from collections import Counter
from itertools import accumulate
from math import comb
import unittest

from carry_return_activation import piles, positions
from defect_front import front
from rank_cover import contacts
from rank_gap_band_tests import witnesses
from rank_gap_capacity import history, peel, restore, span
from rank_release_images import Lap
from snaperz import catalan_number, states


class CapacityTests(unittest.TestCase):
    def test_codes(self):
        hits = Counter()
        for n in range(1, 10):
            for x in states(n):
                for h in (0, 1, 3, 7, 13):
                    rows = history(x, h)
                    seen = 0
                    for y in rows:
                        seen |= contacts(positions(y))
                    if seen != (1 << n)-2:
                        with self.assertRaises(ValueError):
                            span(rows)
                        continue
                    m = span(rows)
                    d = n-m
                    for paired in range(1+int(front(x) is None)):
                        prefix, code = peel(rows, 4, paired)
                        hits[paired, code.kind] += 1
                        self.assertEqual(restore(prefix, code, h), x)
                        self.assertLess(len(prefix), n)
                        j = code.cut
                        self.assertGreaterEqual(span(history(prefix, h)), j)
                        if prefix and paired:
                            self.assertIsNone(front(prefix))
                        if code.kind == "drop":
                            self.assertLess(len(prefix)-j, d)
                            self.assertLessEqual(m-j, 6)
                        else:
                            self.assertEqual(len(prefix)-j, d)
                        if code.kind == "short":
                            y = code.suffix
                            if paired:
                                self.assertIsNone(front(y))
                            excess = list(accumulate(a-1 for a in y))
                            self.assertEqual(excess[-1], 0)
                            self.assertTrue(all(b > 0 for b in excess[paired:-1:paired+1]))
        for kind in ("short", "cross", "drop"):
            for paired in (0, 1):
                self.assertGreater(hits[paired, kind], 0)

    def test_primitives(self):
        for paired in (0, 1):
            batch = paired+1
            counts = [1]
            indecomposable = [0]
            for k in range(1, 10//batch+1):
                n = batch*k
                total = comb(3*k, k)//(2*k+1) if paired else catalan_number(n)
                counts.append(total)
                expected = total-sum(indecomposable[a]*counts[k-a] for a in range(1, k))
                primitive = 0
                for x in states(n):
                    if paired and front(x) is not None:
                        continue
                    if all(sum(x[:i]) > i for i in range(batch, n, batch)):
                        primitive += 1
                self.assertEqual(primitive, batch*expected)
                indecomposable.append(expected)

    def test_packed(self):
        for n in range(2, 19, 2):
            lap = Lap(n)
            for start, stop, a, b, y in witnesses(lap):
                self.assertEqual((a % 2, b % 2), (0, 0))
                x = piles(y)
                self.assertIsNone(front(x))
                h = stop-start-1
                prefix, code = peel(history(x, h), 4, True)
                self.assertEqual(restore(prefix, code, h), x)
