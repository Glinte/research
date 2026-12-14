"""Check the block identities, packed occurrence and finite exposure paths."""

import itertools
import unittest

from carry_return_activation import piles, positions
from defect_front import front
from rank_cover import contacts, step
from rank_gap_branch import BLOCK, PERIOD, driven, launch, path, phase
from rank_gap_finite import finite
from section_prefix_recognizer import section_prefix_clock
from snaperz import sweep


class BranchTests(unittest.TestCase):
    def test_isolated(self):
        rows = [phase(t) for t in range(PERIOD)]
        self.assertEqual(step(rows[-1]), BLOCK)
        self.assertEqual(len(set(rows)), PERIOD)
        self.assertEqual(max(x[-1] for x in rows), 10)
        mask = 0
        for row in rows:
            self.assertIsNone(front(piles(row)))
            mask |= contacts(row)
        self.assertEqual(mask, 2**12-2)
        self.assertEqual(launch(1), (0, 0, 1, 2, 4, 4, 5, 6, 7, 8, 8, 8))
        for bit, a, b in itertools.product(range(2), range(3), range(3)):
            start = driven(launch(bit), 1)
            second = driven(start, a)
            third = driven(second, b)
            self.assertEqual(start[2:4], (-1, -1) if not bit else (1, 1))
            self.assertEqual((start[-1], second[-1], third[-1]), (9, 10, 11))

    def test_packed_occurrence(self):
        # The very same isolated orbit occurs in a genuine gap at width 50.
        x = (0,)*50
        for _ in range(47925):
            x = step(x)
        self.assertLessEqual(x[28]-x[27], 1)
        for t in range(53):
            x = step(x)
            self.assertGreater(x[28]-x[27], 1)
            self.assertGreater(x[40]-x[39], 1)
            self.assertEqual(tuple(j-26 for j in x[28:40]), phase(8+t))
        x = step(x)
        self.assertLessEqual(x[28]-x[27], 1)

    def test_chains(self):
        c = 44
        for bits in itertools.product(range(2), repeat=5):
            n = c+12*len(bits)
            rows = list(path(c, bits))
            self.assertEqual(section_prefix_clock(piles(rows[0])[:17])["next_section_sweeps"], 0)
            seen = set()
            for t, row in enumerate(rows):
                seen.update(row)
                self.assertIsNone(front(piles(row)))
                if t:
                    self.assertEqual(row, positions(sweep(piles(rows[t-1]))))
                for i, bit in enumerate(bits):
                    cut = c+12*i
                    close = c-1+2*i
                    if t < close:
                        self.assertGreater(row[cut]-row[cut-1], 1)
                    if t == close:
                        self.assertEqual(row[cut], cut-1)
                        self.assertEqual(row[cut+2], cut-1+2*bit)
                self.assertEqual(row[-1] == n-1, t == len(rows)-1)
            self.assertEqual(seen, set(range(n)))

            layout, _, _ = finite(rows[0], len(rows))
            v = layout.sinks[0]
            for i in reversed(range(len(bits))):
                cut = c+12*i
                self.assertEqual(v.cut, cut)
                self.assertEqual(v.row, rows[c-1+2*i][:cut+12])
                v = layout.children[v][0]
            self.assertEqual((v.cut, v.row), (1, (0,)*c))
