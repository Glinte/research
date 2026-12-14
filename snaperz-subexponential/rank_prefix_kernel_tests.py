"""Compare the reduced multiplicity calculation with literal physical sweeps."""

import unittest

from arithmetic_return_family import CANONICAL_FAMILIES, sweep_power
from carry_return_activation import positions
from rank_prefix_duration_tests import intervals
from rank_prefix_kernel import bridge, census, height, peak_gap, powers
from rank_release_images import Lap
from snaperz import states, sweep


def section_maximum(r, w):
    """Scan all (r+w+1)-particle section laps for gaps one cut from the end."""
    m = r + w
    prefix = sweep_power((1,) * r, CANONICAL_FAMILIES[r].q)
    best = 0
    seen = set()
    for v in states(w + 1):
        if v in seen:
            continue
        x = prefix + v
        previous_free = True
        ticks = []
        while True:
            if x[:r] == prefix and x[r]:
                seen.add(x[r:])
            x = sweep(x)
            y = positions(x)
            free = y[r] - y[r - 1] >= 2
            ticks.append((previous_free and not free, y[m] - y[m - 1] >= 2))
            previous_free = free
            if x == prefix + v:
                break
        if all(outside_free for _, outside_free in ticks):
            continue
        run = 0
        for close, outside_free in ticks * 2:
            run = run + int(close) if outside_free else 0
            best = max(best, run)
    return best


class KernelMultiplicityTests(unittest.TestCase):
    def test_bridges(self):
        for r in (2, 4, 8, 16):
            q = CANONICAL_FAMILIES[r].q
            prefix = sweep_power((1,) * r, q)
            for w in range(1, 6):
                table = powers(w, q)
                for v in states(w):
                    end, clock, first, high = bridge(v, r, table)
                    x = prefix + v
                    heights = []
                    free = []
                    for _ in range(clock):
                        x = sweep(x)
                        heights.append(height(x))
                        y = positions(x)
                        free.append(y[r] - y[r - 1] >= 2)
                    self.assertEqual(free, [False] * (clock - q) + [True] * q)
                    self.assertEqual(x, prefix + end)
                    self.assertEqual((heights[0], max(heights)), (first, high))

    def test_packed(self):
        for r in (2, 4, 8, 16):
            q = CANONICAL_FAMILIES[r].q
            for n in range(r + 1, r + 7):
                lap = Lap(n)
                gaps = intervals(lap)
                closes = [v for u, v in gaps[r]]
                self.assertEqual(len(closes), census(n - r, r)[1])
                self.assertTrue(all(v - u == q for u, v in gaps[r]))
                rows = lap.rows[1:] + lap.rows[:1]
                self.assertEqual(len({rows[t][:r + 1] for t in closes}), 1)
                for m in range(r + 1, n):
                    bound, _ = census(m - r, r)
                    for a, b in gaps[m]:
                        self.assertLessEqual(sum(a <= t < b for t in closes), bound)

    def test_peak_at_close(self):
        self.assertEqual(peak_gap([(3, 5), (1, 3), (3, 4)]), 3)
        self.assertEqual(peak_gap([(5, 5), (1, 3), (3, 4)]), 2)
        self.assertEqual(peak_gap([(5, 5)]), 0)

    def test_section_sharpness(self):
        for r in (2, 4, 8, 16):
            for w in range(1, 6):
                self.assertEqual(section_maximum(r, w), census(w, r)[0])


if __name__ == "__main__":
    unittest.main()
