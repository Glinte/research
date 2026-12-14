"""Staggered rank sections and the short-witness accounting."""

from itertools import product
from math import comb
import unittest

from carry_return_activation import positions
from rank_cover import contacts, step
from rank_gap_band_tests import witnesses
from rank_gap_peaks import minimum_cost, recover, sample, uneven_recover, uneven_sample
from rank_gap_word import previous
from rank_release_images import Lap
from rank_window_tests import relative
from snaperz import states


class PeakTests(unittest.TestCase):
    def test_uneven(self):
        for n in range(2, 6):
            for state in states(n):
                rows = [positions(state)]
                for _ in range(3):
                    rows.append(step(rows[-1]))
                expected = [float("inf"), float("inf")]
                for times in product(range(4), repeat=n):
                    data, seams = uneven_sample(rows, times)
                    self.assertEqual(uneven_recover(times, data, seams), rows[0])
                    for drift in (0, 1):
                        cost = sum(abs(s - t - drift) for s, t in zip(times, times[1:]))
                        changes = sum(a != b for a, b in zip(data, data[1:]))
                        expected[drift] = min(expected[drift], cost + changes)
                        self.assertLessEqual(sum(map(len, seams)), cost)
                        self.assertLessEqual(sum(abs(a - b) for a, b in zip(data, data[1:])),
                                             n + 2 * cost)
                for drift in (0, 1):
                    cost, times = minimum_cost(rows, drift)
                    data, seams = uneven_sample(rows, times)
                    self.assertEqual(cost, expected[drift])
                    self.assertEqual(uneven_recover(times, data, seams), rows[0])

    def test_sections(self):
        improved = forced = 0
        for n in range(3, 8):
            for state in states(n):
                rows = [positions(state)]
                for _ in range(6):
                    rows.append(step(rows[-1]))
                for a in range(n - 1):
                    for b in range(a + 1, n):
                        data = sample(rows, a, b)
                        left, right, span, section = data
                        expected = min(right[j] - left[i]
                                       for i, j in product(range(7), repeat=2)
                                       if 0 <= i - j <= b - a)
                        self.assertEqual(span, expected)
                        self.assertEqual(recover(*data), rows[0][a:b + 1])
                        self.assertTrue(all(0 <= z <= span for z in section))
                        if b > a + 1 and span < min(y[b] - y[a] for y in rows):
                            improved += 1
                            forced += span == 0
        self.assertGreater(improved, 0)
        self.assertGreater(forced, 0)

    def test_charge(self):
        # A first long promotion at most T ticks away costs only one offset.
        close = far = low = 0
        for n in range(4, 17):
            lap = Lap(n)
            rows = lap.rows[1:] + lap.rows[:1]
            for start, stop, c, h, row in witnesses(lap):
                if not c or stop - start >= 5:
                    continue
                end = stop
                sides = (1 << c) | (1 << h)
                while not lap.masks[end] & sides:
                    end += 1
                if end + 1 - start < 5:
                    continue
                for horizon in (2, 6):
                    if end + 1 - stop <= horizon:
                        close += 1
                        seen = 0
                        for mask in lap.masks[start:end + 1]:
                            seen |= mask
                        a, b = c, h
                        while seen >> a & 1:
                            a -= 1
                        while seen >> b & 1:
                            b += 1
                        x = relative(rows[end][a:b])
                        for _ in range(end + 1 - stop):
                            x = previous(x)
                        self.assertEqual(relative(x[c - a:h - a]), row)
                        continue
                    far += 1
                    window = rows[stop - 1:stop + horizon]
                    self.assertTrue(all(not contacts(y) & sides for y in window))
                    span, offset = min((y[h - 1] - y[c], j) for j, y in enumerate(window))
                    x = relative(window[offset][c:h])
                    low += span < row[-1]
                    for _ in range(offset):
                        x = previous(x)
                    self.assertEqual(x, row)
                    if h - c >= 3:
                        data = sample(window, c, h - 2)
                        self.assertEqual(recover(*data), window[0][c:h - 1])
        self.assertTrue(min(close, far, low) > 0)

    def test_section_volume(self):
        for a, b, x, y in product(range(5), repeat=4):
            self.assertLessEqual(comb(a + x, x) * comb(b + y, y),
                                 comb(a + b + x + y, x + y))
