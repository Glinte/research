"""Exhaust finite clipping and draining from arbitrary Catalan phases."""

import unittest

from carry_return_activation import positions
from rank_cover import contacts
from rank_gap_band_tests import witnesses
from rank_gap_finite import _scan, finite, levels, pool
from rank_gap_leaves import cycle
from rank_gap_root import paths
from rank_gap_tapes import scanned
from rank_gap_word import marks
from rank_prefix_duration_tests import catalan
from rank_release_images import Lap, links
from snaperz import states


def prefix_rows(rows):
    masks = list(map(contacts, rows))
    result = set()
    for b in range(2, len(rows[0])+1):
        for t in links(masks, 0, b, 1):
            if t > 0:
                result.add(rows[t-1][:b])
    return result


def trailing(v):
    """Reconstruct the last-leaf age on the uncut two-sided orbit."""
    if v.cut == 1:
        return 0
    orbit = cycle(v.row)
    last = max(i for i, x in enumerate(orbit) if contacts(x) >> v.cut & 1)
    q = [0]*(len(v.row)+1)
    for moves in marks(orbit[last+1:]):
        q[1] += 1
        for a in sorted(moves, reverse=True):
            q[len(moves[a][1])] += q[a]
            q[a] = 0
    return 1+sum(q[:v.cut])


def charges(v):
    """All possible endpoints at a single time join after v."""
    if v.cut == 1:
        return {v.row}
    orbit = cycle(v.row)
    p = len(orbit)
    h = -trailing(v)
    n = len(v.row)
    result = set()
    for j in range(1, n):
        t = next(u for u in range(h+1, h+p+1)
                 if contacts(orbit[u % p]) >> j & 1)
        seen = 0
        x = orbit[t % p]
        for u in range(t, t-p, -1):
            seen |= contacts(orbit[u % p])
            if u <= h:
                a = max(i for i in range(j) if not seen >> i & 1)
                b = next(i for i in range(j+1, n+1) if not seen >> i & 1)
                result.add(tuple(z-x[a] for z in x[a:b]))
    return result


class FiniteTests(unittest.TestCase):
    def check(self, rows, extra=0):
        n = len(rows[0])
        layout, pieces, prefixes = finite(rows[0], len(rows)+extra)
        rules = layout.children
        self.assertEqual(layout.expand(pieces), rows)
        self.assertEqual(prefixes, prefix_rows(rows))
        self.assertLessEqual(len(rules), (n-1)*len(prefixes)+2*n-3)
        self.assertLessEqual(len(prefixes), (n-1)**2*len(rules))
        counts = paths(rules, n)
        self.assertEqual(sum(m for v, m in counts.items() if v.cut == 1), len(rows))
        for v, kids in rules.items():
            if v.kind != "ordinary":
                self.assertEqual(counts[v], 1)
            if v.kind != "final":
                self.assertIn(v.row, prefixes)
            if v.kind == "ordinary":
                self.assertTrue(all(x.kind == "ordinary" for x in kids))
            self.assertEqual(len(kids), len(set(kids)))
            if v.cut > 1:
                self.assertLess(layout.span[v], catalan(v.cut))
        return {v.kind for v in rules}, max(counts.values())

    def test_intervals(self):
        kinds = set()
        many = clipped = 0
        for n in range(2, 8):
            for state in states(n):
                orbit = cycle(positions(state))
                seen = 0
                for t, row in enumerate(orbit, 1):
                    seen |= contacts(row)
                    if seen != (1 << n)-2:
                        with self.assertRaises(ValueError):
                            finite(orbit[0], t)
                        clipped += 1
                        continue
                    found, hits = self.check(orbit[:t])
                    kinds.update(found)
                    many += hits > 1
                if seen == (1 << n)-2:
                    self.check(orbit, 17*len(orbit)+1)
        self.assertGreater(min(many, clipped), 0)
        self.assertEqual(kinds, {"ordinary", "first", "final"})

    def test_shifted(self):
        for n in range(8, 18):
            rows = tuple(Lap(n).rows)
            for shift in (0, 1, len(rows)//2):
                self.check(rows[shift:]+rows[:shift])

    def test_recursion(self):
        self.assertEqual(list(levels(*scanned(25))),
                         [(82, 23, 120, 57, 51), (100, 19, 8, 12, 8),
                          (27, 11, 5, 8, 7), (5, 3, 2, 2, 2)])

    def test_age(self):
        cache = {}
        for n in range(2, 8):
            for state in states(n):
                row = positions(state)
                orbit = cycle(row)
                seen = 0
                for t, x in enumerate(orbit, 1):
                    seen |= contacts(x)
                    if seen != (1 << n)-2:
                        continue
                    for length in (t, t+len(orbit)):
                        layout, _, _, ages, tails = _scan(row, length, pooled=True)
                        self.assertEqual(layout.period, length)
                        self.assertLessEqual(sum(len(x) for x, _ in tails), n)
                        for v, age in ages.items():
                            if v not in cache:
                                cache[v] = trailing(v)
                            self.assertEqual(age, cache[v])

    def test_pooled_charges(self):
        for n in range(2, 18):
            alphabet, inputs = pool(*scanned(n))
            self.assertLessEqual(inputs, n*n*len(alphabet))
            whole = {y for *_, y in witnesses(Lap(n))}
            covered = set()
            for v in alphabet:
                self.assertIn(v.row, whole)
                extra = charges(v)
                self.assertLessEqual(len(extra), (len(v.row)-1)**2)
                covered.update(extra)
            self.assertTrue(whole <= covered, (n, whole-covered))
