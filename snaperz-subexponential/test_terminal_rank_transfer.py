from collections import Counter
from itertools import accumulate
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep
from terminal_barrier import observed
from terminal_opposite import transfer as balanced
from terminal_rank_transfer import (
    contacts, counts, determinant, gaps, jumps, occupancy, path, positions,
    rank_slice, shifted, transfer,
)
from test_terminal_atoms import vertices
from test_rank_release_speed import path as marker_path, reverse_prefix


def direct(x, horizon, inverse):
    times = [horizon+1]*(len(x)-1)
    for t in range(horizon+1):
        for i, d in enumerate(gaps(x)):
            if d <= 1:
                times[i] = min(times[i], t)
        x = inverse_sweep(x) if inverse else sweep(x)
    return tuple(times)


class ContactTest(TestCase):
    def test_times(self):
        for n in range(1, 10):
            for x in states(n):
                self.assertEqual(occupancy(gaps(x)), x)
                for inverse in (False, True):
                    self.assertEqual(contacts(x, 14, inverse), direct(x, 14, inverse))

    def test_shortening(self):
        both = 0
        for n in range(2, 11):
            for v in vertices(n):
                p = observed(v)
                for _ in range(4):
                    short, left, right = p.reduce()
                    a, b, y = rank_slice(p)
                    self.assertEqual((a, b), (len(left), sum(right or ())))
                    self.assertEqual(y, shifted(short.start))
                    x = positions(shifted(v))
                    self.assertEqual(positions(y), tuple(q-a for q in x[a:len(x)-b]))
                    both += a > 0 and b > 0
                    p = p.then(observed(p.end))
        self.assertGreater(both, 0)

    def test_matrix(self):
        for h in range(7):
            labels = set(jumps(h))
            self.assertEqual(transfer(h, 0), balanced(h))
            expected = []
            for n in range(1, 9):
                by_direction = [Counter(), Counter()]
                for x in states(n):
                    g = gaps(x)
                    for inverse, tally in enumerate(by_direction):
                        if max(direct(x, h, inverse), default=0) <= h:
                            tally[len(g)-sum(g)] += 1
                    edges = path(x, h)
                    if edges is None:
                        self.assertGreater(max(direct(x, h, True)), h)
                        continue
                    self.assertEqual(len(edges), h+n-1)
                    u, recovered = h, ()
                    for edge in edges:
                        if edge is None:
                            u -= 1
                        else:
                            v = u+len(edge)-1
                            self.assertIn((u, v, edge), labels)
                            u = v
                            recovered += edge
                        self.assertIn(u, range(h+1))
                    self.assertEqual((u, recovered), (0, g))
                self.assertEqual(*by_direction)
                expected.append(by_direction[0])
            for z in range(3):
                self.assertEqual(counts(transfer(h, z), 8),
                                 [sum(k*z**d for d, k in c.items()) for c in expected])

    def test_lower_bounds(self):
        for z, a in ((1, 288), (2, 359)):
            self.assertLess(determinant(transfer(8, z), a, 100), 0)

    def test_excess_words(self):
        tallies = [Counter() for _ in range(7)]
        for n in range(2, 10):
            for x in states(n):
                m = positions(x)[-1]
                if x[m] != 1:
                    continue
                y, rows = x[:m], []
                pending = set(range(m))
                for h, tally in enumerate(tallies):
                    rows.append(y)
                    pending = {j for j in pending if not y[j]}
                    if not pending:
                        tally[n-1] += 2**(n-1-m)
                    y = sweep(y)
                if pending:
                    continue
                heights = [list(accumulate((a-1 for a in v), initial=0))
                           for v in rows]
                d = list(map(min, zip(*heights)))
                self.assertEqual(d, sorted(d))
                for t, v in enumerate(rows):
                    for j, a in enumerate(v):
                        if heights[t][j] != d[j]:
                            continue
                        self.assertGreater(a, 0)
                        for bits, sites, _ in marker_path(rows, d, t, j, 6):
                            b, k = t+len(bits), sites[-1]
                            self.assertEqual(heights[b][k], d[j])
                            self.assertEqual(reverse_prefix(rows[b][:k], bits), v[:j])
        for h, tally in enumerate(tallies):
            a = counts(transfer(h, 2), 9)
            for k, number in enumerate(a[1:], 1):
                self.assertEqual(number-2*a[k-1], tally[k])
