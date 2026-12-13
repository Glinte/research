"""Recover periods without an identified return marker."""

from itertools import product
import unittest

from local_history_words import Words
from site_periods import Periods, compressed, periods, short_shift, shortest
from snaperz import states, sweep


def reference(row):
    rows = [row]
    x = sweep(row)
    while x != row:
        rows.append(x)
        x = sweep(x)
    n = len(rows)
    sites = tuple(next(d for d in range(1, n+1)
                       if not n % d and c[d:] == c[:-d]) for c in zip(*rows))
    return Periods(n, sites, sum(x[-1] for x in rows))


class SitePeriods(unittest.TestCase):
    def test_packed_full_prefix(self):
        for n in range(1, 23):
            packed = periods((n,)+(0,)*(n-1))
            self.assertEqual(packed.sites[:18], (packed.period,)*min(18, n))

    def test_two_suffix_observations(self):
        for i in range(1, 8):
            for u in states(i):
                eroder = u
                for h in range(1, 2*i+4):
                    eroder = sweep(eroder)
                    if eroder[-1]:
                        eroder = eroder[:-1]
                    if not eroder:
                        break
                else:
                    continue
                for n in range(max(h, i+1), 2*i+4):
                    row = u + (n-i,) + (0,)*(n-i-1)
                    for _ in range(h):
                        row = sweep(row)
                    self.assertGreaterEqual(row[0], n+i-h)
                    for _ in range(n+i-1-h):
                        row = sweep(row)
                    self.assertTrue(all(row[:i]))
                    self.assertEqual(row[i:] == (1,)*(n-i), h == i)

    def test_all_cycles(self):
        for n in range(1, 10):
            seen = set()
            for row in states(n):
                if row in seen:
                    continue
                want = reference(row)
                self.assertEqual(periods(row), want)
                if n <= 7:
                    self.assertEqual(compressed(row), want)
                for _ in range(want.period):
                    seen.add(row)
                    row = sweep(row)

    def test_empty_suffix(self):
        for n in range(2, 9):
            seen = set()
            for row in states(n):
                if row in seen:
                    continue
                out = periods(row)
                rows = []
                for _ in range(out.period):
                    rows.append(row)
                    seen.add(row)
                    row = sweep(row)
                for i in range(1, n):
                    masses = [sum(x[i:]) for x in rows]
                    if min(masses):
                        continue
                    flux = [v-masses[t-1] for t, v in enumerate(masses)]
                    d = out.sites[i]
                    self.assertEqual(shortest(masses*2), d)
                    self.assertEqual(shortest(flux*2), d)
                    self.assertTrue(all(d % q == 0 for q in out.sites[i:]))
            packed = periods((n,)+(0,)*(n-1))
            self.assertEqual(packed.sites[:2], (packed.period,)*2)

    def test_distinct_clocks(self):
        row = (1, 2, 1, 0, 1, 1)
        want = Periods(6, (3, 3, 3, 1, 2, 2), 3)
        for _ in range(6):
            self.assertEqual(periods(row), want)
            self.assertEqual(compressed(row), want)
            row = sweep(row)

    def test_strictly_shorter(self):
        # The supplied blocks have silent last sites and pairwise
        # coprime periods. No site needs a whole joint lap.
        row = (1, 2, 1, 0) + (1, 2, 1, 1, 0) + (1, 2, 3, 1, 0, 0, 0)
        want = reference(row)
        self.assertEqual((want.period, max(want.sites)), (231, 11))
        self.assertGreater(want.period, 4*max(want.sites))
        self.assertEqual(periods(row), want)
        self.assertEqual(compressed(row), want)

    def test_shortest(self):
        for bound in range(1, 6):
            w = Words()
            for bits in product(range(2), repeat=2*bound+1):
                expected = next((d for d in range(1, bound+1) if bits[d:] == bits[:-d]), None)
                self.assertEqual(short_shift(w, w.build(bits), bound), expected)

    def test_invalid(self):
        for row in ((), (0, 2), (3, -1), (2, 0, 0), (3, 1), (1.0,)):
            for count in (periods, compressed):
                with self.assertRaises(ValueError):
                    count(row)
