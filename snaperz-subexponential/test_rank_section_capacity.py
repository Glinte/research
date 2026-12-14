"""Numerical certificates, packed gap checks and prescribed section histories."""

from itertools import accumulate, pairwise
from unittest import TestCase

from rank_section_capacity import certificate, construct, matrix
from test_rank_block_mass import lap
from test_rank_charge_head import section_clock
from test_rank_charge_seventeen import inverse


def block(zeros):
    return tuple(int(i not in zeros) for i in range(435))


class CapacityTests(TestCase):
    def test_bounds(self):
        for step in (1, 2):
            for upper in (False, True):
                self.assertTrue(all(certificate(step, upper)))
        self.assertEqual(matrix(2, False)[0][0], 1621140188992194444701881625761731807571877809)

    def test_packed(self):
        patterns = set()
        for n in (18, 19, 21, 24, 26, 28, 31, 34, 36, 40):
            rows = lap(n)
            starts, _ = section_clock(rows)
            for t, s in zip(starts, starts[1:]+[len(rows)], strict=True):
                c, b = rows[t][0]-16, rows[s % len(rows)][0]-16
                holes = [i for i in range(435) if not rows[t+16+i][17]]
                gaps = [y-x for x, y in pairwise([-c, *holes, 434+b])]
                self.assertGreaterEqual(min(gaps), 2)
                flags = [x == 2 for x in gaps]
                self.assertEqual(flags[2:], flags[:-2])
                if len(flags) > 2:
                    patterns.add(tuple(flags[:2]))
        self.assertGreater(len(patterns), 1)

    def check_run(self, step, c, blocks):
        x = construct(c, blocks, step)
        self.assertEqual(sum(x), len(x))
        self.assertGreaterEqual(min(a-i for i, a in enumerate(accumulate(x), 1)), 0)
        if step == 2:
            for i in range(2, len(x), 2):
                a, b = x[i-1:i+1]
                self.assertTrue((not a and not b % 2) or (a % 2 and b % 2))
        # Crop only outside the backward dependency region of the final read.
        left = sum(466+b for b in c[1:])
        x = x[:18+left]
        for j, bits in enumerate(blocks):
            self.assertEqual(x[:17], (16+c[j],)+(0,)*16)
            seen = []
            for t in range(466+c[j+1]):
                if 16 <= t < 451:
                    seen.append(int(x[16] and x[17] > 0))
                x = inverse(x)[:-1]
            self.assertEqual(tuple(seen), bits)
        self.assertEqual(x[:17], (18,)+(0,)*16)

    def test_construct(self):
        self.check_run(1, [2, 3, 1, 2, 2],
                       [block({1, 4, 9, 434}), block(range(0, 433, 3)),
                        block({2, 426, 430, 433}), block(())])
        self.check_run(2, [2, 4, 2, 2],
                       [block({2, 6, 430, 434}), block(range(0, 433, 4)), block(())])
