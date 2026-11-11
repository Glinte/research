from collections import Counter
from math import gcd
from random import Random
import unittest

from affine_interval_orbits import (Pairing, Weight, marked_orbit_sum, orbit_sums,
                                    pairing, periodic_fold)


def explicit_orbits(size, pairings, weights):
    parents = list(range(size + 1))
    def root(x):
        while parents[x] != x:
            parents[x] = parents[parents[x]]
            x = parents[x]
        return x
    for g in pairings:
        for x in range(g.a, g.b + 1):
            y = x + g.c - g.a if g.sign == 1 else g.a + g.d - x
            parents[root(x)] = root(y)
    sums = {}
    for w in weights:
        for x in range(w.lo, w.hi + 1):
            total = sums.setdefault(root(x), [0] * len(w.slope))
            total[:] = [a + b for a, b in zip(total, w.at(x))]
    return {x: tuple(v) for x, v in sums.items()}, [root(x) for x in range(size + 1)]


class AffineIntervalTests(unittest.TestCase):
    def check_system(self, size, pairings, weights, root):
        expected, representatives = explicit_orbits(size, pairings, weights)
        work = Counter()
        actual = orbit_sums(size, pairings, weights, work)
        expanded = Counter(w.at(x) for w in actual['weights']
                           for x in range(w.lo, w.hi + 1))
        self.assertEqual(expanded, Counter(expected.values()))
        self.assertEqual(actual['orbits'], len(expected))
        self.assertEqual(marked_orbit_sum(size, pairings, weights, root),
                         expected[representatives[root]])

    def test_all_small_single_pairings(self):
        for size in range(1, 13):
            weights = [Weight(1, size, (2, 0), (-7, 1))]
            for width in range(1, size + 1):
                for a in range(1, size - width + 2):
                    for c in range(a, size - width + 2):
                        for sign in (-1, 1):
                            self.check_system(size, [Pairing(a, a + width - 1, c,
                                                             c + width - 1, sign)],
                                              weights, size // 2 + 1)

    def test_random_full_pseudogroups_and_affine_folds(self):
        random = Random(93842)
        for _ in range(2000):
            size = random.randrange(1, 71)
            pairings = []
            for _ in range(random.randrange(16)):
                width = random.randrange(1, size + 1)
                a, c = (random.randrange(1, size - width + 2) for _ in range(2))
                pairings.append(pairing(a, a + width - 1, c, c + width - 1,
                                        random.choice((-1, 1))))
            cuts = sorted({1, size + 1, *[random.randrange(1, size + 2)
                                        for _ in range(random.randrange(6))]})
            weights = [Weight(a, b - 1, (random.randrange(-5, 6), 0),
                              (random.randrange(-10, 11), 1)) for a, b in zip(cuts, cuts[1:])]
            self.check_system(size, pairings, weights, random.randrange(1, size + 1))
            period = random.randrange(1, size + 1)
            folded = periodic_fold(weights, 1, period, 2)
            expected = [[0, 0] for _ in range(period)]
            for w in weights:
                for x in range(w.lo, w.hi + 1):
                    expected[(x - 1) % period] = [a + b for a, b in
                                                   zip(expected[(x - 1) % period], w.at(x))]
            self.assertEqual([w.at(x) for w in folded for x in range(w.lo, w.hi + 1)],
                             [tuple(v) for v in expected])

    def test_huge_gcd_orbits_and_reflections(self):
        size = 2**5000 + 19
        t, u = 257 * (2**400 + 1), 257 * (2**500 + 3)
        pairings = [Pairing(1, size - step, step + 1, size) for step in (t, u)]
        weights = [Weight(1, size, (2, 5, 0), (3, -1, 1))]
        root = 2**1001 + 17
        period = gcd(t, u)
        first = 1 + (root - 1) % period
        count = 1 + (size - first) // period
        positions = count * (2 * first + (count - 1) * period) // 2
        work = Counter()
        self.assertEqual(marked_orbit_sum(size, pairings, weights, root, work),
                         (2 * positions + 3 * count, 5 * positions - count, count))
        self.assertLess(work['rounds'], 20)
        reflection = [Pairing(1, size, 1, size, -1)]
        self.assertEqual(marked_orbit_sum(size, reflection, weights, root),
                         (2 * (size + 1) + 6, 5 * (size + 1) - 2, 2))
        middle = (size + 1) // 2
        self.assertEqual(marked_orbit_sum(size, reflection, weights, middle), weights[0].at(middle))

    def test_euclidean_rotation_with_binary_length(self):
        previous, size = 1, 1
        for _ in range(500):
            previous, size = size, previous + size
        pairings = [Pairing(1, size - previous, previous + 1, size),
                    pairing(size - previous + 1, size, 1, previous)]
        work = Counter()
        weights = [Weight(1, size, (1, 0), (0, 1))]
        self.assertEqual(marked_orbit_sum(size, pairings, weights, size // 3, work),
                         (size * (size + 1) // 2, size))
        self.assertLess(work['rounds'], 1000)

    def test_input_validation_and_cap(self):
        self.assertEqual(orbit_sums(0, [], []), dict(orbits=0, weights=[]))
        with self.assertRaises(ValueError):
            marked_orbit_sum(3, [], [Weight(1, 2, (0,), (1,))], 1)
        with self.assertRaises(ValueError):
            marked_orbit_sum(3, [Pairing(1, 4, 1, 4)], [Weight(1, 3, (0,), (1,))], 1)
        with self.assertRaises(RuntimeError):
            orbit_sums(10, [Pairing(1, 9, 2, 10)], [Weight(1, 10, (0,), (1,))],
                       max_rounds=1)


if __name__ == '__main__':
    unittest.main()
