from itertools import product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from facilitated_sweep import gaps, idle_count, layers, scheduled
from gap_walks import (advance, edges, extrema, incoming, legal, lift, packed, scatter,
                       support_peaks, valleys, walks)
from snaperz import states


def cycles(n, period, parity=0):
    # All rooted unit-speed cycles with a common clock parity.
    for y in range(parity, n+1, 2):
        for directions in product((-1, 1), repeat=period):
            if sum(directions):
                continue
            row = [y]
            for d in directions:
                row.append(row[-1]+d)
            if min(row) >= 0 and max(row) <= n:
                yield tuple(row)


def direct(ys):
    n = len(ys)
    for i, t in enumerate(zip(*ys)):
        if sorted(t) != list(t):
            return False
    for s in range(len(ys[0])-1):
        a = tuple(y[s] for y in ys)
        d = tuple(y[s]-y[s-1 if s else -2] for y in ys)
        if tuple(y[s+1]-y[s] for y in ys) != scatter(a, d, n):
            return False
    return True


class GapWalkTest(TestCase):
    def test_scattering(self):
        for n in range(1, 10):
            for x in states(n):
                z = gaps(x)
                for j, layer in enumerate(layers(n)):
                    start = incoming(z, j == 0)
                    self.assertEqual(edges(*start), z)
                    end = advance(*start)
                    self.assertEqual(end, incoming(scheduled(z, layer), j == 1))

    def test_packed(self):
        for n in range(1, 23):
            stats = packed(n)
            self.assertEqual(stats, idle_count(n))
            ys = walks(n)
            self.assertTrue(legal(ys))
            self.assertEqual(len(ys[0]), 2*stats["period"]+1)
            x = (n,)+(0,)*(n-1)
            rows = []
            for _ in range(stats["period"]):
                rows.append(x)
                x = inverse_sweep(x)
            predicted = support_peaks(n, rows)
            for i, y in enumerate(ys):
                self.assertEqual(extrema(y), [a[:2] for a in predicted[i]])
                if i < n-1:
                    tags, points = valleys(y, ys[i+1])
                    self.assertEqual(tags, "".join(a[2] for a in predicted[i]))
                    self.assertEqual(points, extrema(ys[i+1], False))
                    self.assertEqual(lift(y, tags), ys[i+1])

    def test_iff(self):
        for n, length in [(1, 4), (2, 8), (3, 6), (4, 4)]:
            for parity in (0, 1):
                paths = list(cycles(n, length, parity))
                for ys in product(paths, repeat=n):
                    self.assertEqual(legal(ys), direct(ys), ys)

    def test_peak_options(self):
        for k in range(2, 11, 2):
            for y in cycles(5, k):
                peaks = extrema(y)
                for tags in product("STO", repeat=len(peaks)):
                    if set(tags) == {"O"}:
                        continue
                    shared = {t for (t, _), v in zip(peaks, tags) if v == "S"}
                    denied = any(y[(t+d) % k] == y[t] and (t+d) % k not in shared
                                 for t in shared for d in (-2, 2))
                    if denied:
                        with self.assertRaises(ValueError):
                            lift(y, tags)
                        continue
                    z = lift(y, tags)
                    self.assertEqual(valleys(y, z)[0], "".join(tags))
                    expected = {t for (t, _), v in zip(peaks, tags) if v != "O"}
                    expected.update((t+d) % k for t in shared for d in (-1, 1))
                    self.assertEqual({t for t in range(k) if y[t] == z[t]}, expected)
                    self.assertTrue(all(a <= b for a, b in zip(y, z)))

    def test_errors(self):
        for invalid in [(), [(1, 2, 1)], [(1, 1, 1)]]:
            self.assertFalse(legal(invalid))
        for bad in ["O", "X", "SS"]:
            with self.assertRaises(ValueError):
                lift((1, 0, 1), bad)
        with self.assertRaises(ValueError):
            packed(0)
        with self.assertRaises(ValueError):
            walks(-1)
