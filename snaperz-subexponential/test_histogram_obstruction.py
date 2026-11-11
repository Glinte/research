"""Independent physical checks of the histogram obstruction witnesses."""

from collections import Counter
from itertools import product
from math import gcd
import unittest

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from histogram_obstruction import (canonical_alias, completion, completion_path,
                                   forcing_pair, histogram, interior_pair,
                                   root, section_pair)
from histogram_obstruction_audit import deterministic_classes
from snaperz import states, sweep
from template_synthesis import prefix_color


def first_inverse_hit(state, limit):
    for elapsed in range(1, limit + 1):
        state = inverse_sweep(state)
        if state[-1] == 1:
            return elapsed
    return None


class HistogramTests(unittest.TestCase):
    def test_every_small_histogram_has_the_claimed_completion_path(self):
        for n in range(1, 10):
            catalogue = set(states(n))
            for parts in {histogram(x) for x in catalogue}:
                state = completion(parts)
                self.assertEqual(histogram(state), parts)
                self.assertIn(state, catalogue)
                work = Counter()
                path = completion_path(parts, work)
                self.assertEqual(len(path) - 1, n - len(parts))
                self.assertEqual(path[-1], (1,) * n)
                self.assertEqual([len(h) for h in path], list(range(len(parts), n + 1)))
                self.assertEqual(work['completion_sweeps'], len(path) - 1)
        self.assertEqual(ErasureClassifier().classify(completion((2, 2)))[0], 4)

    def test_actual_forcing_edges(self):
        for n in range(3, 101):
            a, b = forcing_pair(n)
            self.assertEqual(sweep(a), b)
            self.assertEqual(len(histogram(a)), len(histogram(b)))

    def test_canonical_alias_and_first_inverse_times(self):
        for n in range(3, 41):
            a, b = canonical_alias(n)
            self.assertEqual(a, sweep(root(n)))
            self.assertEqual(b, inverse_sweep(root(n)))
            self.assertEqual(histogram(a), histogram(b))
            self.assertEqual(first_inverse_hit(a, n), n)
            self.assertEqual(first_inverse_hit(b, n), n - 2)

    def test_static_clock_pairs_and_root_promises(self):
        classifier = ErasureClassifier()
        for prefix in ((), root(4), root(5) + root(2)):
            for m in range(4, 14):
                a, b = interior_pair(m, prefix)
                self.assertEqual(histogram(a), histogram(b))
                self.assertEqual(a[:len(prefix)], b[:len(prefix)])
                self.assertEqual(a[-1], b[-1])
                self.assertEqual(first_inverse_hit(a, m), 1)
                self.assertEqual(first_inverse_hit(b, m), m - 1)
                for state in (a, b):
                    self.assertEqual(prefix_color(state[:3]), 0)
                    self.assertEqual(second_color(state), 0)
                    # Independent finite membership checks; the uniform proof
                    # instead uses root-append closure.
                    if m <= 6 and not prefix:
                        self.assertEqual(classifier.classify(state)[0], 0)
            for m in range(6, 20):
                a, b = section_pair(m, prefix)
                self.assertEqual(histogram(a), histogram(b))
                self.assertEqual(a[:len(prefix)], b[:len(prefix)])
                self.assertEqual((a[-1], b[-1]), (1, 1))
                self.assertEqual(first_inverse_hit(a, 9), 9)
                self.assertEqual(first_inverse_hit(b, 9), 4)
                for state in (a, b):
                    self.assertEqual(prefix_color(state[:3]), 0)
                    self.assertEqual(second_color(state), 0)

    def test_two_cycle_bound_is_sharp_on_the_canonical_width_four_orbit(self):
        state, root_state, seen, elapsed, collision_gcd = root(4), root(4), {}, 0, 0
        while not elapsed or state != root_state:
            h = histogram(state)
            if h in seen:
                collision_gcd = gcd(collision_gcd, elapsed - seen[h])
            else:
                seen[h] = elapsed
            elapsed += 1
            state = sweep(state)
        self.assertEqual(elapsed, 6)
        self.assertEqual(gcd(collision_gcd, elapsed), 2)

    def test_quotient_constraint_solver_against_all_small_partitions(self):
        for n in range(1, 4):
            subsets = [{i for i in range(n) if mask >> i & 1} for mask in range(1, 1 << n)]
            for edges in product(subsets, repeat=n):
                expected = 0
                for colors in product(range(n), repeat=n):
                    successors = {}
                    for i, targets in enumerate(edges):
                        successors.setdefault(colors[i], set()).update(colors[j] for j in targets)
                    if all(len(targets) == 1 for targets in successors.values()):
                        expected = max(expected, len(set(colors)))
                self.assertEqual(deterministic_classes(edges, Counter()), expected)

    def test_invalid_inputs(self):
        for parts in ((), (0,), (-1, 2), (1.0,)):
            with self.assertRaises(ValueError):
                completion(parts)
        for constructor, value in ((root, 0), (canonical_alias, 2),
                                   (forcing_pair, 2), (interior_pair, 3), (section_pair, 5)):
            with self.assertRaises(ValueError):
                constructor(value)
        with self.assertRaises(ValueError):
            interior_pair(4, (0, 2))
        with self.assertRaises(ValueError):
            section_pair(6, (2,))


if __name__ == '__main__':
    unittest.main()
