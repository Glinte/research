from itertools import accumulate
from unittest import TestCase

from gap_walks import from_valleys, legal
from rank_mask_head_cycle import clock_peaks, clock_row, section_row
from snaperz import sweep


class HeadCycleTest(TestCase):
    def test_scattering(self):
        for p in range(9, 61, 3):
            q = p // 3
            width = 2 * q * q + 6 * q - 5
            walks = []
            for groups in clock_peaks(p):
                # Negating heights exchanges peaks with valleys.
                points = sorted(
                    ((group.first() + 2 * j * group.stride) % (2 * p), -group.height)
                    for group in groups
                    for j in range(group.count)
                )
                walk = tuple(-y for y in from_valleys(points, 2 * p))
                self.assertGreaterEqual(min(walk), len(walks))
                walks.append(walk)
            self.assertEqual(len(walks), q * (q + 3) // 2 + 3)
            self.assertEqual(set(walks[-1]), {width - 1, width})
            walks.extend([walks[-1]] * (width - len(walks)))
            self.assertTrue(legal(walks))

    def test_clock(self):
        for p in range(9, 61, 3):
            x = clock_row(p, 0)
            for t in range(1, p + 1):
                y = clock_row(p, t)
                self.assertEqual(sweep(y), x)
                self.assertEqual(y[:2], (t, p - 1 if t < p else 0))
                self.assertEqual(y[2] == 0, t == p - 1)
                x = y
            self.assertEqual(x, clock_row(p, 0))

    def test_section(self):
        # Exercise both shortening and lengthening the final zero padding.
        for p in (468, 501):
            q = p // 3
            start = section_row(p)
            self.assertEqual(len(start), 2 * q * q + 6 * q - 5 + p - 482)
            self.assertEqual(min(start), 0)
            self.assertEqual(sum(start), len(start))
            self.assertTrue(all(m >= i for i, m in enumerate(accumulate(start), 1)))
            x = start
            visits = []
            for t in range(p):
                if not any(x[1:17]):
                    visits.append((t, x[0] - 16))
                x = sweep(x)
            self.assertEqual(visits, [(0, p - 466)])
            self.assertEqual(x, start)
