"""Finite-state checks of the coupled prefix comparison and period bounds."""

from collections import deque
from unittest import TestCase

from paired_clamp import advance, fill_time, period_bound
from paired_layers import paired_count


class PairedClamp(TestCase):
    def test_all_reachable_comparisons(self):
        for b in range(1, 11):
            seen = {(w, w, p) for w in range(1 << b) for p in (0, 1)}
            todo = deque(seen)
            while todo:
                a, c, p = todo.popleft()
                for k in range(1, b+1):
                    mask = (1 << k)-1
                    self.assertGreaterEqual((a & mask).bit_count(), (c & mask).bit_count())
                if a != c:
                    first = ((a ^ c) & -(a ^ c)).bit_length()-1
                    i = first - ((first-p) % 2)
                    self.assertTrue(all(a >> j & 1 for j in range(i+1, b, 2)))
                    if i >= 0:
                        self.assertGreaterEqual(a >> i & 1, c >> i & 1)
                u = advance(a, b, p, 1)
                for supply in (0, 1):
                    key = u, advance(c, b, p, supply), 1-p
                    if key not in seen:
                        seen.add(key)
                        todo.append(key)

    def test_bounds(self):
        for m in range(1, 18):
            bounds = [period_bound(m, b) for b in range(m, 3*m+2)]
            self.assertEqual(bounds, sorted(bounds))
            self.assertEqual(bounds[-1], paired_count(2*m)["period"])

    def test_fill(self):
        self.assertEqual(fill_time(0b1111, 4, 0), 0)
        self.assertEqual(fill_time(0b0011, 4, 1), 5)
        for p in (0, 1):
            self.assertIsNone(fill_time(0b000010011, 9, p))
            self.assertIsNone(fill_time(0b000001101, 9, p))
