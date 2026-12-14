"""Verify the critical cylinder formula and endpoint replay accounting."""

from fractions import Fraction
import unittest

from carry_return_activation import positions
from local_score_obstruction import sector
from rank_cover import contacts, step
from rank_gap_band_tests import witnesses
from rank_gap_tail import blocks, probability
from rank_release_images import Lap
from snaperz import states


class TailTests(unittest.TestCase):
    def test_weights(self):
        counts = [0, 0]
        for n in range(1, 10):
            for x in states(n):
                start = positions(x)
                for h in (0, 1, 2, 6):
                    pieces = list(blocks(start, h))
                    row = start
                    peak = row[-1]
                    for _ in range(h):
                        row = step(row)
                        peak = max(peak, row[-1])
                    for paired in range(1+int(sector(x) is not None)):
                        wt, slack = probability(pieces, paired)
                        self.assertEqual(slack, n-1-peak)
                        if paired:
                            expected = Fraction(4, 27)**(n//2)*Fraction(3, 2)**slack
                        else:
                            expected = Fraction(1, 4)**n * 2**slack
                        self.assertEqual(wt, expected)
                        counts[paired] += len(pieces) > 1
        self.assertGreater(min(counts), 30)

    def test_replay(self):
        for n in range(2, 15):
            lap = Lap(n)
            for s, t, a, b, y in witnesses(lap):
                seen = 0
                for mask in lap.masks[s:t-1]:
                    seen |= mask
                cut = next(i-a for i in range(a+1, b) if not seen >> i & 1)
                for u in range(s+1, t+1):
                    x = lap.rows[u % len(lap.rows)][a:b]
                    z = tuple(p-x[0] for p in x)
                    for _ in range(t-u):
                        self.assertFalse(contacts(z) >> cut & 1)
                        z = step(z)
                    self.assertTrue(contacts(z) >> cut & 1)
                    self.assertEqual(z, y)
