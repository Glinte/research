"""Actual packed masses at both clocks, including empty exterior cuts."""

from bisect import bisect_left
from unittest import TestCase

from height_two_certificate import local_height
from test_rank_strip_queries import full_lap


class ClippedColumns(TestCase):
    def test_retime(self):
        for n in range(2, 25, 2):
            rows = full_lap(n)[:-1]
            p = len(rows)
            for i in range(n+1):
                ordinary = [bisect_left(x, i) for x in rows]
                reflected = [sum(a <= ordinary[(t+n-a) % p] for a in range(1, n+1))
                             for t in range(p)]
                for t in range(p):
                    self.assertEqual(reflected[t], bisect_left(rows[-t], i))
                    self.assertEqual(ordinary[t-1] > ordinary[t],
                                     i-1 in rows[t] and i in rows[t])
                    self.assertEqual(reflected[(t+1) % p] > reflected[t],
                                     i-1 in rows[-t] and i in rows[-t])

    def test_reverse_box(self):
        for n in (16, 22):
            heights = [tuple(bisect_left(x, i)-i for i in range(n+1))
                       for x in full_lap(n)]
            for a in range(n):
                b = min(a+5, n)
                current = heights[-1][a:b+1]
                for h in reversed(heights[:-1]):
                    internal = tuple(local_height(current[i-1], current[i], current[i+1])
                                     for i in range(1, b-a))
                    current = (h[a], *internal, h[b])
                    self.assertEqual(current, h[a:b+1])
