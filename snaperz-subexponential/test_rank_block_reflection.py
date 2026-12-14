"""Check the two readings of one block mass on inverse packed laps."""

from bisect import bisect_left
from itertools import accumulate, pairwise
from unittest import TestCase

from test_rank_block_mass import lap


def replay(n, initial, right, deadlines, totals, reflected):
    """Use times relative to the start of this factor, including in deadlines."""
    row = initial
    left = right + sum(row)
    active = list(deadlines)
    yield row
    for t, total in enumerate(totals[1:], 1):
        # If no column is active, the last site is empty.
        step = bisect_left(active, t+1) if active else 1
        new_right = right + step
        new_left = new_right + total
        active = active[step:]
        for a in range(max(left, new_right) + 1, new_left + 1):
            active.append(t + reflected[a-1])
        assert len(active) == total
        assert not active or active[0] > t
        flow = [new_left - left - 1]
        flow.extend(x*(y == 0) - (x > 0) for x, y in pairwise(row))
        flow.append(step - 1)
        row = tuple(x + flow[j] - flow[j+1] for j, x in enumerate(row))
        yield row
        left, right = new_left, new_right


class BlockReflectionTests(TestCase):
    def test_all_starts(self):
        for n in range(1, 16):
            rows = lap(n)
            p = len(rows)
            masses = [tuple(accumulate(x, initial=0)) for x in rows]
            for t, row in enumerate(rows):
                k = min(p+2, 2*n+1)
                for r in range(1, n+1):
                    clock = [u+n-masses[(t+u) % p][r] for u in range(n+1)]
                    right = clock[0]
                    for l in range(r-1, -1, -1):
                        left = n - masses[t][l]
                        deadlines = [bisect_left(clock, a) for a in range(right+1, left+1)]
                        # At most r-i distinct departure times in the part
                        # of the active interval belonging to site i.
                        for i in range(l, r):
                            j = n - masses[t][i+1] - right
                            part = deadlines[j:j+row[i]]
                            self.assertLessEqual(len(set(part)), r-i)
                            self.assertLessEqual(len(set(part[r-1-i:])), 1)
                        self.assertLessEqual(len(set(deadlines)), (r-l)*(r-l+1)//2)
                        expected = [rows[(t+u) % p][l:r] for u in range(k)]
                        totals = list(map(sum, expected))
                        reflected = [sum(rows[(-t-u) % p][l:r]) for u in range(k+n)]
                        result = replay(n, row[l:r], right, deadlines, totals, reflected)
                        self.assertEqual(list(result), expected)

    def test_column_lengths(self):
        for n in (6, 12, 19, 21):
            rows = lap(n)
            p = len(rows)
            masses = [tuple(accumulate(x, initial=0)) for x in rows]
            for a in range(1, p+1):
                # The first crossings all lie in [a-n, a].
                times = [
                    next(t for t in range(a-n, a+1) if t+n-masses[t % p][j] >= a)
                    for j in range(n+1)
                ]
                self.assertEqual(tuple(y-x for x, y in pairwise(times)), rows[(1-a) % p])
