import unittest

from mass_prefix import project
from peak_gap_passage import lift
from peak_gap_release import last
from rank_release_adaptive import Adaptive, Jump
from snaperz import sweep


def lap(n):
    x = (n,) + (0,)*(n-1)
    while True:
        yield x
        x = sweep(x)
        if x[0] == n:
            break


def active(x):
    """Cuts at which rank m+1 did not just take a free stay."""
    p = [i for i, a in enumerate(x) for _ in range(a)]
    return {m for m in range(1, len(x)) if p[m] <= p[m-1]+1}


def scan(x, minimum):
    missing = set(range(minimum, len(x)))
    ticks = visits = 0
    while True:
        visits += x[-1]
        x = sweep(x)
        cut = max(missing) if ticks else None
        ticks += 1
        missing -= active(x)
        if not missing:
            return Jump(x, ticks, visits, cut)


class AdaptiveTests(unittest.TestCase):
    def test_jumps(self):
        table = Adaptive()
        for n in range(1, 21):
            for x in lap(n):
                for minimum in {1, max(1, n//2), max(1, n-3), n}:
                    self.assertEqual(table.jump(x, minimum), scan(x, minimum))

    def test_counts_and_projections(self):
        for n in range(1, 23):
            orbit = tuple(lap(n))
            for minimum in range(1, n+1):
                table = Adaptive()
                count = table.packed(n, minimum)
                self.assertEqual(count["period"], len(orbit))
                self.assertEqual(count["visits"], sum(x[-1] for x in orbit))
                # All passages are witnessed by actual phases at the stated deficit.
                widths = {len(y)+s for y, s in table.passages}
                projected = {project(x, m) for x in orbit for m in widths}
                for y, s in table.passages:
                    self.assertIn(lift(y, s), projected)
                    self.assertGreaterEqual(2*(len(y)-1-last(y)), minimum-len(y))

    def test_samples(self):
        for n, minimum, period, visits, jumps in (
                (28, 1, 7520, 78, 91),
                (34, 17, 8920, 3492, 166),
                (40, 1, 21606, 608, 95)):
            result = Adaptive().packed(n, minimum)
            self.assertEqual((result["period"], result["visits"], result["jumps"]),
                             (period, visits, jumps))

    def test_validation(self):
        for args in ((0,), (True,), (3, 0), (3, 4), (3, 1.0)):
            with self.assertRaises(ValueError):
                Adaptive().packed(*args)
