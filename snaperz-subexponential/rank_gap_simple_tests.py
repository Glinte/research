"""Check the representative and width charges on actual grid samples."""

import unittest
from functools import reduce
from itertools import product
from operator import or_

from carry_return_activation import positions
from rank_cover import contacts
from rank_gap_escape import clip, mirror
from rank_gap_leaves import cycle
from rank_gap_simple import census, factors, sample, select
from rank_prefix_duration_tests import catalan
from rank_window_arcs import packed
from snaperz import states


class SimpleTests(unittest.TestCase):
    def test_select(self):
        for size in range(1, 8):
            words = list(product(range(2), repeat=size))
            for k in range(1, size+2):
                for allowance in range(3):
                    chosen = list(select(words, k, allowance))
                    seen = set()
                    for word in chosen:
                        additions = factors(word, k)-seen
                        self.assertGreater(len(additions), k*allowance)
                        seen.update(additions)
                    for word in words:
                        self.assertLessEqual(len(factors(word, k)-seen), k*allowance)

    def test_two_representatives(self):
        for n in range(2, 13):
            lap = list(packed(n))
            for block in (1, 2, 4, 8):
                size = 2*block
                for j in range(n):
                    word = bytes(mirror(r)[j] for r in lap)
                    stream = (word*(1+(2*size)//len(word)))[:2*size]
                    for end in range(size+1):
                        for k in range(1, size+1):
                            old = factors(stream[:size], k) | factors(stream[end:end+size], k)
                            self.assertLessEqual(len(factors(stream[:end+size], k)-old), k-1)

    def test_prefix_or_width_loss(self):
        right = 0
        for n in range(2, 7):
            for state in states(n):
                y = positions(state)
                lap = cycle(y)
                if reduce(or_, map(contacts, lap)) != (1 << n)-2:
                    continue
                rows = lap[:clip(y, len(lap), mirror)]
                for k in (1, 2, 4):
                    for offset in range(2*k):
                        starts = range((-offset) % (2*k), len(rows)-2*k+1, 2*k)
                        for s, prefix in zip(starts, sample(rows, k, offset), strict=True):
                            group = rows[s:s+2*k]
                            seen = reduce(or_, map(contacts, group))
                            cuts = [i for i in range(1, n) if not seen >> i & 1]+[n]
                            b = cuts[0]
                            self.assertEqual(prefix, tuple(r[:b] for r in group))
                            if b == n:
                                continue
                            self.assertGreater(catalan(b), 2*k)
                            self.assertEqual(len(set(prefix)), 2*k)
                            right += 1
                            for row in group:
                                w = mirror(row)
                                for a, end in zip([0]+cuts[:-1], cuts, strict=True):
                                    q = row[a]
                                    top = row[end]-1 if end < n else n
                                    x = tuple(i-q for i in row[a:end])
                                    expected = (mirror(x)+(0,)*n)[:top-q]
                                    self.assertEqual(w[q:top], expected)
                                    if end < n:
                                        self.assertEqual(w[top], 2)
        self.assertGreater(right, 0)

    def test_grid(self):
        with self.assertRaises(ValueError):
            tuple(sample(packed(5), 0))
        self.assertEqual(census(packed(25), 128, 9, 10, 2), (14, 14, 14, 5, 2))
