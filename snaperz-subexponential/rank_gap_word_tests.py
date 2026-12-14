"""A maximal letter is enough to replay even the smaller letters around it."""

from functools import reduce
from operator import or_
import unittest

from carry_return_activation import positions
from rank_cover import contacts
from rank_gap_descent_tests import pools
from rank_gap_word import anchor, decode, intrinsic, orbit_word, replay, word
from rank_release_images import Lap
from rank_window_tests import relative
from snaperz import states


class GapWordTests(unittest.TestCase):
    def check_factor(self, xs, letters):
        k = len(xs)
        code = anchor(letters)
        seen = reduce(or_, map(contacts, xs))
        self.assertFalse(seen >> len(code[0]) & 1)
        b = next(a for a in range(1, len(xs[0])+1) if not seen >> a & 1)
        self.assertEqual(decode(code, k), xs[-1][:b])
        self.assertEqual(replay(code, k), letters)

    def test_isolated_cycles(self):
        # Exercise arbitrary Catalan input, including permanently free cuts.
        for n in range(1, 8):
            for x in states(n):
                y = positions(x)
                letters = orbit_word(y)
                for k in {1, 2, 5, len(letters)+1}:
                    f = (letters*(k//len(letters)+1))[:k]
                    for i, row in enumerate(f):
                        if len(row) == len(anchor(f)[0]):
                            self.assertEqual(replay((row, i), k), f)

    def test_gaps(self):
        corrections = 0
        for n in range(2, 20):
            lap = Lap(n)
            output = lap.rows[1:]+lap.rows[:1]
            for (a, l, r), endpoints in pools(lap).items():
                xs = [relative(x[a:]) for x in output[l:r]]
                raw = word(xs)
                letters = intrinsic(xs)
                if not a:
                    self.assertEqual(letters, raw)
                self.assertLessEqual(len(set(raw)), len(endpoints)+1)
                self.assertLessEqual(len(set(letters)), len(endpoints)+n)
                self.assertTrue(set(endpoints) <=
                                {y[:b] for y in set(letters) for b in range(2, len(y)+1)})
                seen = 0
                for x, short, full in zip(xs, raw, letters):
                    self.assertEqual(short, full[:len(short)])
                    if short != full:
                        self.assertTrue(contacts(x) & ~seen)
                        corrections += 1
                    seen |= contacts(x)
                kset = range(1, len(xs)+1) if n < 12 else {1, 2, 3, 7, 16, len(xs)}
                for k in kset:
                    for i in range(len(xs)-k+1):
                        self.check_factor(xs[i:i+k], letters[i:i+k])
        self.assertGreater(corrections, 0)
