from collections import Counter
from fractions import Fraction
from math import comb
import random
import unittest

from arithmetic_return_family import inverse_sweep
from bulk_renewal import (pointed_probability, sample_pointed, statistics,
                         width_probability, width_tail_bound)
from inverse_defect_timer import catalan
from snaperz import states, sweep


def marked_ancestors(tree, marked):
    """Independent preorder parser; return strict ancestors of marked vertex."""
    parents, pending = [], [(-1, 1)]
    for i, degree in enumerate(tree):
        while pending and pending[-1][1] == 0:
            pending.pop()
        parent, count = pending[-1]
        pending[-1] = (parent, count - 1)
        parents.append(parent)
        if degree:
            pending.append((i, degree))
    ancestors = []
    parent = parents[marked]
    while parent != -1:
        ancestors.append(parent)
        parent = parents[parent]
    return ancestors


class BulkRenewalTests(unittest.TestCase):
    def test_exact_spine_probabilities(self):
        for q in (Fraction(1, 5), Fraction(1, 3), Fraction(2, 5)):
            rho = q / (1 - q)
            for n in range(8):
                mass = Fraction(0)
                for x in states(n):
                    tree = x + (0,)
                    for marked in range(n + 1):
                        spine = set(marked_ancestors(tree, marked))
                        probability = (1 - rho) * rho ** len(spine)
                        for i, degree in enumerate(tree):
                            p = (1 - q) * q ** degree
                            if i in spine:
                                probability *= degree * p / rho / degree
                            else:
                                probability *= p
                        self.assertEqual(probability, pointed_probability(q, x, marked))
                        mass += probability
                self.assertEqual(mass, width_probability(q, n))

    def test_pointed_degree_enumerator(self):
        # All possible positions, including the permanent separator.
        for n in range(1, 10):
            counts = Counter(a for x in states(n) for a in x + (0,))
            self.assertEqual(counts, {a: comb(2 * n - a - 1, n - 1)
                                      for a in range(n + 1)})

    def test_sampled_shapes_and_spines(self):
        rng, work = random.Random(71293), Counter()
        for q in (Fraction(0), Fraction(1, 4), Fraction(2, 5), Fraction(49, 100)):
            for _ in range(64):
                record = sample_pointed(q, rng, work)
                x, offset = record['state'], record['offset']
                self.assertEqual(catalan(x), x)
                self.assertTrue(0 <= offset <= len(x))
                self.assertEqual(record['marked_depth'],
                                 len(marked_ancestors(x + (0,), offset)))
        self.assertEqual(work['samples'], 256)
        self.assertEqual(work['child_tasks'], work['offspring_vertices'] - 256)

    def test_permanent_separators_both_directions(self):
        for n in range(6):
            for x in states(n):
                for m in range(4):
                    for y in states(m):
                        line = x + (0,) + y + (0,)
                        self.assertEqual(sweep(line), sweep(x) + (0,) + sweep(y) + (0,))
                        self.assertEqual(inverse_sweep(line),
                                         inverse_sweep(x) + (0,) + inverse_sweep(y) + (0,))

    def test_means_tail_and_domain(self):
        self.assertEqual(statistics(Fraction(49, 100))['mean_block_width_at_cell'],
                         Fraction(2499, 2))
        for q in (Fraction(0), Fraction(1, 4), Fraction(2, 5)):
            total = Fraction(0)
            for n in range(40):
                total += width_probability(q, n)
                self.assertGreaterEqual(total, 1 - width_tail_bound(q, n))
                self.assertLessEqual(total, 1)
        for q in (Fraction(1, 2), Fraction(3, 4), Fraction(-1, 4)):
            with self.assertRaises(ValueError):
                sample_pointed(q, random.Random(1))


if __name__ == '__main__':
    unittest.main()
