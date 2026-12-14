"""Read the left total in inverse time and the right one in reflected time."""

from bisect import bisect_left
from itertools import accumulate, pairwise
from random import Random
from unittest import TestCase

from test_rank_block_mass import lap


def recover(initial, split, middle, left, reflected_right):
    """Use a short past at the common cut. All clock indices are relative."""
    n = len(middle)-1
    clock = [u-value for u, value in enumerate(middle)]
    row = initial
    right = clock[-1] - sum(initial[split:])
    assert len(reflected_right) >= len(left)+n-1
    assert sum(initial[:split]) == left[0]
    yield row
    for t, mass in enumerate(left[1:], 1):
        inside = [x*(y == 0) - (x > 0) for x, y in pairwise(row)]
        if right == clock[-1]:
            step = 1
        else:
            step = 0
            for a in range(right+1, clock[-1]+1):
                entry = bisect_left(clock, a) - n
                due = entry + reflected_right[a-1]
                assert due >= t
                if due > t:
                    break
                step += 1
        mid_flux = inside[split-1]
        flow = [mid_flux + mass-left[t-1], *inside, step-1]
        row = tuple(x + j - k for x, (j, k) in zip(row, pairwise(flow), strict=True))
        right += step
        clock.append(clock[-1]+1+mid_flux)
        assert sum(row[:split]) == mass
        assert sum(row[split:]) == clock[-1] - right
        yield row


class MixedTests(TestCase):
    def check_replay(self, rows, prefix, l, m, r, start, length):
        n = len(rows[0])
        p = len(rows)

        def total(t, a, b):
            return prefix[t % p][b]-prefix[t % p][a]

        past = [prefix[t % p][m] for t in range(start-n, start+1)]
        left = [total(t, l, m) for t in range(start, start+length)]
        right = [total(-t, m, r) for t in range(start, start+length+n)]
        result = recover(rows[start][l:r], m-l, past, left, right)
        expected = [rows[t % p][l:r] for t in range(start, start+length)]
        self.assertEqual(list(result), expected)

    def test_every_split(self):
        for n in range(2, 13):
            rows = lap(n)
            prefix = [tuple(accumulate(x, initial=0)) for x in rows]
            for t in range(len(rows)):
                for l in range(n-1):
                    for m in range(l+1, n):
                        for r in range(m+1, n+1):
                            self.check_replay(rows, prefix, l, m, r, t, n+2)

    def test_longer_intervals(self):
        rng = Random(621)
        for n in (13, 14, 17, 18, 21, 22):
            rows = lap(n)
            prefix = [tuple(accumulate(x, initial=0)) for x in rows]
            for _ in range(60):
                cuts = sorted(rng.sample(range(n+1), 3))
                start = rng.randrange(len(rows))
                self.check_replay(rows, prefix, *cuts, start, len(rows)+2)

