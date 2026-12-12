import unittest
from collections import Counter
from functools import lru_cache

from cut_time_native import (
    PAIR, census, certify, cross, guarded, insert, lift, native_suffix,
    paired, power, reflection, terminal, trailing, witness,
)
from cut_time_peaks import rho
from reverse_erasure import record
from snaperz import states


def native(n):
    """Aligned even sector by the 2-Dyck encoding."""

    def visit(x, remaining):
        if len(x) == n:
            if not remaining:
                yield x
            return
        balanced = n == 2 * remaining + len(x)
        for a in range(int(balanced), remaining + 1):
            for b in range(remaining - a + 1):
                pair = (2 * a - 1, 2 * b + 1) if a else (0, 2 * b)
                yield from visit(x + pair, remaining - a - b)

    return visit((), n // 2)


def gap(y, unit=2):
    d, x = 1, power(y, -unit)
    while not x[-1]:
        d += 1
        x = power(x, -unit)
    return d, x


@lru_cache(None)
def query(kind, n, length):
    total = 0
    if kind == "Q":
        for v in native(n):
            for _ in range(length):
                if terminal(v):
                    break
                v = paired(v, -1)
            else:
                total += 1
        return total
    for v in native(n - 2):
        y = v + PAIR
        g, x = gap(y)
        if length == g and (kind == "G" or guarded(y) and guarded(reflection(x))):
            total += 1
    return total


def future(w, d):
    """First terminal times under arbitrary paired arrivals over d steps."""
    if terminal(w):
        return {0}
    if not d:
        return {None}
    a = future(paired(w), d - 1)
    b = future(paired(PAIR + w), d - 1)
    return {i + 1 if i is not None else None for i in a | b}


class NativeTests(unittest.TestCase):
    def test_spectra(self):
        for unit, excluded in [(1, {3, 5, 7}), (2, {2, 4})]:
            for g in range(1, 50):
                y = witness(g, unit)
                self.assertEqual(y is None, g in excluded)
                if y is not None:
                    self.assertEqual(gap(y, unit)[0], g)
                    self.assertIsNotNone(record(y, 6))

    def test_ordinary_and_native_bounds(self):
        for unit in (1, 2):
            for k in range(9 if unit == 1 else 8):
                domain = states(k) if unit == 1 else native(2 * k)
                for v in domain:
                    y = v + (1,) * unit
                    l = trailing(y, unit)
                    g, x = gap(y, unit)
                    c = certify(y, unit)
                    self.assertGreaterEqual(g, c.lower)
                    self.assertEqual(g == c.lower, c.reflected_source is not None)
                    if g == c.lower:
                        self.assertEqual(reflection(x), c.reflected_source)
                    else:
                        self.assertGreaterEqual(g, 3 * l + 3 - 2 // unit)

    def test_lifts(self):
        for unit in (1, 2):
            for h in range(3, 20):
                y = witness(h, unit)
                if y is None:
                    continue
                x = gap(y, unit)[1]
                for r in range(1, (h + 1) // 2):
                    for j in (1, 2):
                        if j == 2 and (unit == 1 or r % 3 != 1):
                            continue
                        u = lift(y, h, r, j, unit)
                        g, z = gap(u, unit)
                        self.assertEqual(g, 2 * h + 3 * (j - 1) + 2 - unit)
                        self.assertEqual(reflection(z),
                                         lift(reflection(x), h, r, j, unit))

    def test_native_census(self):
        for n in range(2, 19, 2):
            hist = Counter()
            for v in native(n - 2):
                y = v + PAIR
                hist[trailing(y), gap(y)[0]] += 1
            for l in range(1, 1 + n // 2):
                for g in range(1, 2 * l + 7):
                    terms = census(n, l, g)
                    self.assertEqual(sum(query(*t) for t in terms), hist[l, g],
                                     (n, l, g, terms))

    def test_crossing(self):
        for l in range(2, 10):
            for j in range(1, l):
                w = native_suffix(l, j)
                u = native_suffix(l, l - j)
                self.assertEqual(reflection(w), paired(u, 1 - l))
                if j <= 2:
                    self.assertEqual(w, paired(u, l + 2 - j))
                for h in (1, 3, 7, 12, 17):
                    y = witness(h)
                    z = insert(y, l, j)
                    if not z:
                        continue
                    _, x = gap(y)
                    t = h + l + j
                    self.assertGreaterEqual(gap(z)[0], t)
                    self.assertEqual(reflection(paired(z, -t)),
                                     cross(reflection(x), h, l, j))

    def test_small_width_certificates(self):
        for m in range(8, 17, 2):
            self.assertEqual(rho((m,) + (0,) * (m - 1), 3)[:7],
                             (4, 0, 0, 0, 2, 0, 2))
        expected = {(2, 1, 3): 6, (2, 1, 6): 9,
                    (3, 1, 7): 12, (3, 2, 3): 9, (3, 2, 7): 12}
        for l, j in [(2, 1), (3, 1), (3, 2)]:
            for h in range(3, l + 7 - j):
                if h == 4:
                    continue
                t = h + l + j
                out = cross(PAIR, h, l, j)
                possible = future(out, 2 * l + 6 - t)
                g = expected.get((l, j, h))
                self.assertEqual(possible, {None if g is None else g - t})


if __name__ == "__main__":
    unittest.main()
