from collections import Counter
from math import comb, factorial, gcd
from random import Random
import unittest

import affine_interval_orbits as affine
from polynomial_interval_orbits import (Pairing, Weight, marked_orbit_sum, multiply,
                                        orbit_sums, pairing, periodic_fold, power_prefix)


def explicit(size, pairings, weights):
    parents = list(range(size + 1))
    def find(x):
        while parents[x] != x:
            parents[x] = parents[parents[x]]
            x = parents[x]
        return x
    for g in pairings:
        for x in range(g.a, g.b + 1):
            y = x + g.c - g.a if g.sign == 1 else g.a + g.d - x
            parents[find(x)] = find(y)
    values = {}
    for w in weights:
        for x in range(w.lo, w.hi + 1):
            total = values.setdefault(find(x), [0] * len(w.polynomials))
            total[:] = [a + b for a, b in zip(total, w.at(x))]
    return {key: tuple(value) for key, value in values.items()}, [find(x) for x in range(size + 1)]


class PolynomialIntervalTests(unittest.TestCase):
    def test_signed_power_sums_and_recoordinating(self):
        for stop in range(-25, 26):
            expected = tuple(sum(i**k for i in range(stop)) if stop >= 0
                             else -sum(i**k for i in range(stop, 0)) for k in range(13))
            self.assertEqual(power_prefix(stop, 12), expected)
        w = Weight(4, 18, ((-4, 3, 0, -7, 11), (2,)))
        for sign in (-1, 1):
            for shift in (-31, 0, 23):
                moved = w.recoordinate(sign, shift)
                for x in range(w.lo, w.hi + 1):
                    self.assertEqual(moved.at(sign * x + shift), w.at(x))

    def test_random_polynomial_orbits_and_folds(self):
        random = Random(87109)
        for _ in range(1200):
            size, degree = random.randrange(1, 51), random.randrange(8)
            pairings = []
            for _ in range(random.randrange(12)):
                width = random.randrange(1, size + 1)
                a, c = (random.randrange(1, size - width + 2) for _ in range(2))
                pairings.append(pairing(a, a + width - 1, c, c + width - 1, random.choice((-1, 1))))
            cuts = sorted({1, size + 1, *[random.randrange(1, size + 2) for _ in range(5)]})
            weights = [Weight(a, b - 1, (tuple(random.randrange(-4, 5) for _ in range(degree + 1)),
                                         (1,))) for a, b in zip(cuts, cuts[1:])]
            expected, representatives = explicit(size, pairings, weights)
            work = Counter()
            actual = orbit_sums(size, pairings, weights, work)
            self.assertEqual(Counter(w.at(x) for w in actual['weights'] for x in range(w.lo, w.hi + 1)),
                             Counter(expected.values()))
            self.assertEqual(actual['orbits'], len(expected))
            root = random.randrange(1, size + 1)
            self.assertEqual(marked_orbit_sum(size, pairings, weights, root), expected[representatives[root]])
            self.assertLessEqual(work['maximum_weight_degree'], degree)
            base, period = random.randrange(-20, 41), random.randrange(1, size + 1)
            folded = periodic_fold(weights, base, period, 2)
            explicit_fold = [[0, 0] for _ in range(period)]
            for w in weights:
                for x in range(w.lo, w.hi + 1):
                    index = (x - base) % period
                    explicit_fold[index] = [a + b for a, b in zip(explicit_fold[index], w.at(x))]
            self.assertEqual([w.at(x) for w in folded for x in range(w.lo, w.hi + 1)],
                             [tuple(x) for x in explicit_fold])

    def test_binary_interval_high_degree_binomial_identity(self):
        size = 2**1000 + 31
        polynomial, polynomials = (1,), [(1,)]
        for degree in range(1, 33):
            polynomial = multiply(polynomial, (1 - degree, 1))
            polynomials.append(polynomial)
        weights = [Weight(1, size, tuple(polynomials))]
        work = Counter()
        answer = marked_orbit_sum(size, [Pairing(1, size - 1, 2, size)], weights, size // 3, work)
        expected = (size,) + tuple(factorial(d) * comb(size + 1, d + 1) for d in range(1, 33))
        self.assertEqual(answer, expected)
        self.assertLess(work['rounds'], 5)
        self.assertEqual(work['maximum_weight_degree'], 32)

    def test_binary_gcd_and_reflection_moments(self):
        size = 2**1000 + 19
        steps = (17 * (2**200 + 1), 17 * (2**300 + 3))
        pairings = [Pairing(1, size - step, 1 + step, size) for step in steps]
        weights = [Weight(1, size, ((0, 0, 0, 1), (1,)))]
        root, step = 2**401 + 7, gcd(*steps)
        first = 1 + (root - 1) % step
        count = (size - first) // step + 1
        s1 = count * (count - 1) // 2
        s2 = count * (count - 1) * (2 * count - 1) // 6
        s3 = s1**2
        cubes = count * first**3 + 3 * first**2 * step * s1 + 3 * first * step**2 * s2 + step**3 * s3
        self.assertEqual(marked_orbit_sum(size, pairings, weights, root), (cubes, count))
        reflection = [Pairing(1, size, 1, size, -1)]
        self.assertEqual(marked_orbit_sum(size, reflection, weights, root),
                         (root**3 + (size + 1 - root)**3, 2))
        midpoint = (size + 1) // 2
        self.assertEqual(marked_orbit_sum(size, reflection, weights, midpoint), (midpoint**3, 1))

    def test_affine_compatibility_and_input_limits(self):
        pairings = [Pairing(1, 61, 7, 67), Pairing(4, 35, 18, 49, -1)]
        weights = [affine.Weight(1, 23, (3, -7), (12, 4)), affine.Weight(24, 67, (2, 0), (-1, 1))]
        polynomial = [Weight(w.lo, w.hi, tuple((b, a) for a, b in zip(w.slope, w.offset))) for w in weights]
        for root in range(1, 68):
            self.assertEqual(marked_orbit_sum(67, pairings, polynomial, root),
                             affine.marked_orbit_sum(67, pairings, weights, root))
        self.assertEqual(orbit_sums(0, [], []), dict(orbits=0, weights=[]))
        with self.assertRaises(ValueError):
            orbit_sums(10, [], [Weight(1, 9, ((1,),))])
        with self.assertRaises(ValueError):
            Weight(1, 10, ((0, 0.5),))
        with self.assertRaises(RuntimeError):
            orbit_sums(10, [Pairing(1, 9, 2, 10)], [Weight(1, 10, ((0, 0, 1),))], max_rounds=1)


if __name__ == '__main__':
    unittest.main()
