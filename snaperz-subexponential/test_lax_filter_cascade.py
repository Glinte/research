from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import unittest

from lax_filter_cascade import (
    coverage, enumerate_pair_hull, expected_survivors, passes,
    projection_filters, whitelist_false_positive,
)
from snaperz import states


class LaxFilterTests(unittest.TestCase):
    def test_exact_random_chain_expectations_against_every_chain(self):
        positives = [(0, 0, 0), (1, 1, 1)]
        negatives = [x for x in product((0, 1), repeat=3) if x not in positives]
        filters = projection_filters(positives, 2)
        result = coverage(negatives, filters)
        self.assertEqual(result['histogram'].get(0, 0), 0)
        for length in range(4):
            counts = [sum(passes(x, [filters[i] for i in order]) for x in negatives)
                      for order in product(range(3), repeat=length)]
            self.assertEqual(expected_survivors(result['histogram'], 3, length),
                             Fraction(sum(counts), len(counts)))
            counts = [sum(passes(x, [filters[i] for i in order]) for x in negatives)
                      for order in combinations(range(3), length)]
            self.assertEqual(expected_survivors(result['histogram'], 3, length, False),
                             Fraction(sum(counts), len(counts)))

    def test_independent_filter_draws_do_not_remove_a_shared_blind_spot(self):
        histogram = {0: 1, 4: 9}
        for draws in (1, 2, 10, 100):
            self.assertEqual(expected_survivors(histogram, 4, draws), 1)

    def test_whitelist_formula_and_storage_bound_by_exhaustive_hashes(self):
        for p in range(1, 5):
            for q in range(1, 4):
                hashes = list(product(range(q), repeat=p+1))
                probability = Fraction(sum(row[-1] in row[:-1] for row in hashes), len(hashes))
                predicted = whitelist_false_positive(p, q)
                self.assertEqual(probability, predicted)
                occupied = Fraction(sum(len(set(row[:-1])) for row in hashes), len(hashes))
                self.assertEqual(occupied, q*predicted)
                self.assertGreaterEqual(occupied, p*(1-predicted))

    def test_pair_hull_search_is_exact_when_complete_and_honest_when_capped(self):
        positive = [(4, 0, 0, 0), (1, 1, 1, 1)]
        filters = projection_filters(positive, 2)
        expected = [x for x in states(4) if passes(x, filters)]
        result = enumerate_pair_hull(positive)
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['accepted_states_seen'], len(expected))
        self.assertEqual(enumerate_pair_hull(positive, node_cap=1)['status'], 'node_cap')


if __name__ == '__main__':
    unittest.main()
