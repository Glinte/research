"""Direct search for disjoint driven windows and a width-31 ambiguity."""

from itertools import combinations
import unittest

from rank_gap_drive import best_pair, groups
from rank_gap_forest import Forest
from rank_release_images import Lap


def explicit(lap, key, u, v):
    rows = lap.rows+lap.rows[:1]
    a, c, b, _, _ = key
    starts = [max(j for j in range(t) if j == 0 or lap.masks[j-1] >> c & 1)+1
              for t in (u, v)]
    minimum = max(u-starts[0], v-starts[1])
    limit = min(u-1, len(lap.rows)-v, (v-u-1)//2)
    for radius in range(limit, minimum-1, -1):
        times = range(-radius, radius+1)
        if any(lap.masks[t+e-1] >> j & 1 for j in (a, b) for t in (u, v) for e in times):
            continue
        for start, stop in ((a, c), (c, b)):
            for i, j in combinations(range(start, stop-1), 2):
                if rows[u][i:j+2] == rows[v][i:j+2]:
                    continue
                if all(rows[u+e][h:h+2] == rows[v+e][h:h+2] for h in (i, j) for e in times):
                    return radius
    return -1


class DriveTests(unittest.TestCase):
    def test_all_pairs(self):
        for n in range(2, 14):
            lap = Lap(n)
            for key, times in groups(Forest(n)):
                for u, v in combinations(times, 2):
                    pair = best_pair(lap, key, u, v)
                    self.assertEqual(-1 if pair is None else pair.radius, explicit(lap, key, u, v))

    def test_hidden_rank(self):
        lap = Lap(31)
        u, v = 8432, 106870
        key = (0, 30, 31, 29, 8)
        pair = best_pair(lap, key, u, v)
        self.assertEqual(pair.radius, 32)
        for t in (u, v):
            self.assertEqual(lap.rows[t][29], 29)
            self.assertEqual([j for j in range(15) if lap.masks[t-j-1] >> 30 & 1], [0, 14])
            seen = 0
            for mask in lap.masks[t-14:t]:
                seen |= mask
            self.assertEqual(seen, (1 << 31)-2)
            self.assertGreaterEqual(lap.rows[t+1][19]-lap.rows[t+1][18], 2)
        left = lap.rows[u-32:u+33]
        right = lap.rows[v-32:v+33]
        self.assertTrue(all(x[:17]+x[28:] == y[:17]+y[28:] for x, y in zip(left, right)))
        self.assertEqual((left[32][19:21], right[32][19:21]), ((17, 17), (17, 18)))

        def gaps(x):
            return tuple(min(2, x[j]-x[j-1]) for j in range(16, 30))

        self.assertFalse(set(map(gaps, left)) & set(map(gaps, right)))
