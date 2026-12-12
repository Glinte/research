"""Controls for the shared suffix and for full projected paths."""

from collections import Counter
import unittest

from arithmetic_return_family import inverse_sweep
from mass_prefix import partial_sweep, project
from peak_gap_double import between, cone, count, high, marker_counts
from peak_gap_graph import reflect
from snaperz import states, sweep


def words(w, m):
    if m == 0:
        yield (0,)*w
    elif m <= w:
        for i in range(m+1):
            for u in words(w-1, m-i):
                yield (i,)+u


def matches(x, m, reverse, cap):
    def visible(y):
        u = project(y, m)
        return reflect(u) if reverse else u
    y = visible(x)
    for i in range(cap):
        x = inverse_sweep(x) if reverse else sweep(x)
        y = partial_sweep(y)
        if visible(x) != y:
            return i
    return cap


class TestDouble(unittest.TestCase):
    def test_word(self):
        for k in range(6):
            for d in range(1, 5):
                power = [(x, x) for x in words(k+d, k+1) if x[0]]
                for t in range(6):
                    for q in range(k+1):
                        for p in range(k+1):
                            expected = sum(y[0] > q and all(x[:p+1])
                                           for x, y in power)
                            self.assertEqual(count(k, d, q, p, t), expected)
                            if q >= t:
                                self.assertEqual(high(k, d, q, p, t), expected)
                            if p <= t and t < 4:
                                self.assertEqual(cone(k, d, q, p, t), expected)
                    power = [(x, sweep(y)) for x, y in power]

    def test_columns(self):
        for n in range(1, 8):
            for m in range(1, n+1):
                observed = Counter()
                for y in states(n):
                    x = project(y, m)
                    f, g = (matches(y, m, reverse, 4)
                            for reverse in (False, True))
                    for i in range(f+1):
                        for j in range(g+1):
                            observed[x, i, j] += 1
                for x in states(m):
                    for i in range(5):
                        for j in range(5):
                            self.assertEqual(between(x, n-m, i, j),
                                             observed[x, i, j],
                                             (x, n-m, i, j))

    def test_threshold(self):
        for t in range(10):
            j = max(i for i, a in enumerate(marker_counts(t, t)) if a)
            k = 18+18+t-2*j
            self.assertEqual(count(k-1, 3, 18, 18, t), 0)
            self.assertEqual(count(k, 3, 18, 18, t), marker_counts(t, t)[j])


if __name__ == "__main__":
    unittest.main()
