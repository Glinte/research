"""Exhaust circular coverings and cross-check samples against literal phases."""

from functools import lru_cache
import unittest

from rank_cover import contacts
from rank_gap_leaves import cycle
from rank_release_images import Lap
from rank_window_arcs import cover, grid, minimum, packed


def brute(points, period, diameter):
    """Enumerate all interval placements, then solve set cover on a bit mask."""
    masks = []
    for start in range(period):
        masks.append(sum(1 << i for i in points if (i-start) % period <= diameter))

    @lru_cache(None)
    def cost(left):
        if not left:
            return 0
        return 1+min(cost(left & ~m) for m in masks if m & (left & -left))

    return cost(sum(1 << i for i in points))


class ArcTests(unittest.TestCase):
    def test_circle(self):
        for p in range(1, 10):
            for mask in range(1 << p):
                points = [i for i in range(p) if mask >> i & 1]
                for diameter in range(p+1):
                    self.assertEqual(minimum(points, diameter, p), brute(points, p, diameter))

    def test_trajectories(self):
        for n in range(2, 8):
            orbit = cycle((0,)*n)
            for radius in (0, 1, 2, 4, 17):
                for mod in (1, 2, 3, 5):
                    ids = [i for i in range(len(orbit)) if (i*i+2*i+1) % mod < 2]
                    marks = {orbit[i] for i in ids}
                    self.assertEqual(cover(marks, radius), brute(ids, len(orbit), 2*radius))

    def test_samples(self):
        savings = 0
        for n in range(2, 20):
            lap = Lap(n)
            p = len(lap.rows)
            for k, rows in grid(packed(n), [1, 2, 3, 7, 16, 32, 128, 512]).items():
                expected, first = set(), set()
                for s in range(0, p-2*k+1, k):
                    mask = 0
                    for t in range(s+1, s+2*k+1):
                        mask |= lap.masks[t-1]
                    w = next((i for i in range(1, n) if not mask >> i & 1), n)
                    end = lap.rows[(s+2*k) % p][:w]
                    expected.add(end)
                    for t in range(s+1, s+2*k+1):
                        mask &= ~lap.masks[t-1]
                        if not mask & ((1 << w)-2):
                            x = lap.rows[t % p][:w]
                            first.add(x)
                            orbit = cycle(x)
                            self.assertEqual(orbit[(s+2*k-t) % len(orbit)], end)
                            break
                self.assertEqual(rows, expected)
                count = cover(rows, k)
                self.assertLessEqual(count, len(first))
                savings += len(first)-count
        self.assertGreater(savings, 100)
