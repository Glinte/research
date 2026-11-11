from itertools import permutations
from random import Random
import unittest

from interval_order import isometry_pieces
from snaperz import catalan_number, states, sweep
from tower_interval_obstruction import (affine_order_bound, affine_pieces,
    arbitrary_order_bound, audit_order,
    break_witness, continuations, lower_bound, tower_decode, tower_encode,
    tower_rank, tower_unrank, two_level_order)


def randomized_orders(bases, rng):
    bases = list(bases)
    rng.shuffle(bases)
    inner, outer = {}, {}
    for base in bases:
        order = list(range(base[0]+1))
        rng.shuffle(order)
        inner[base] = order
        for u in order:
            middle = tower_encode(base, u)
            order2 = list(range(middle[0]+1))
            rng.shuffle(order2)
            outer[middle] = order2
    return bases, inner, outer


class TowerIntervalTests(unittest.TestCase):
    def test_codec_partition_and_polynomial_ranking(self):
        for width in range(1, 9):
            domain = list(states(width))
            ranked = {tower_rank(state): state for state in domain}
            self.assertEqual(set(ranked), set(range(catalan_number(width))))
            self.assertEqual(continuations(1, width-1), catalan_number(width))
            for rank, state in ranked.items():
                self.assertEqual(tower_unrank(width, rank), state)
                if width > 1:
                    base, phase = tower_decode(state)
                    self.assertEqual(tower_encode(base, phase), state)
            if width >= 3:
                bases = sorted(states(width-2), key=tower_rank)
                self.assertEqual(two_level_order(bases), [ranked[i] for i in range(len(domain))])

    def test_natural_order_witness_does_not_depend_on_base_permutation(self):
        for width in range(4, 6):
            bases = list(states(width-2))
            for ordered in permutations(bases):
                domain = two_level_order(ordered)
                ranks = {x: i for i, x in enumerate(domain)}
                checked = 0
                for base in bases:
                    if base[0] < 2:
                        continue
                    witness = break_witness(base)
                    left, right = map(ranks.__getitem__, witness["adjacent_inputs"])
                    images = tuple(map(ranks.__getitem__, witness["images"]))
                    self.assertEqual(right, left+1)
                    self.assertNotEqual(abs(images[1]-images[0]), 1)
                    checked += 1
                self.assertEqual(checked, lower_bound(width)["forced_cuts"])

    def test_arbitrary_local_reorderings_preserve_the_obstruction(self):
        rng = Random(76101)
        for width in range(6, 10):
            bases = list(states(width-2))
            for _ in range(15):
                order, inner, outer = randomized_orders(bases, rng)
                result = audit_order(order, inner, outer)
                bound = arbitrary_order_bound(width)
                self.assertGreaterEqual(result["forced_cuts_checked"], bound["forced_cuts"])
                self.assertGreaterEqual(result["actual_isometry_pieces"], bound["minimum_isometry_pieces"])
                if width >= 8:
                    self.assertGreaterEqual(result["actual_affine_pieces"],
                                             affine_order_bound(width)["minimum_affine_pieces"])

    def test_closed_bound_counts_all_forced_columns(self):
        for width in range(6, 12):
            expected = sum(max(base[0]-3, 0) for base in states(width-2))
            self.assertEqual(arbitrary_order_bound(width)["forced_cuts"], expected)
            if width >= 8:
                affine_expected = sum(max(base[0]-5, 0) for base in states(width-2))
                self.assertEqual(affine_order_bound(width)["forced_cuts"], affine_expected)

    def test_affine_partition_against_independent_dynamic_programming(self):
        for values in permutations(range(7)):
            minimum = [0]+[len(values)+1]*len(values)
            for end in range(1, len(values)+1):
                for start in range(end):
                    differences = {values[i+1]-values[i] for i in range(start, end-1)}
                    if len(differences) <= 1:
                        minimum[end] = min(minimum[end], minimum[start]+1)
            self.assertEqual(affine_pieces(values), minimum[-1])

    def test_isometry_composition_uses_additive_piece_budget(self):
        # Independent exhaustive check of the composition lemma, including
        # reflections, for every pair of permutations on four points.
        values = list(permutations(range(4)))
        for first in values:
            for second in values:
                composition = [second[i] for i in first]
                self.assertLessEqual(isometry_pieces(composition),
                                     isometry_pieces(first)+isometry_pieces(second)-1)

    def test_ranking_does_not_need_a_domain_table(self):
        for width in (32, 64, 128):
            for rank in (0, catalan_number(width)//3, catalan_number(width)-1):
                state = tower_unrank(width, rank)
                self.assertEqual(tower_rank(state), rank)
            self.assertEqual(tower_unrank(width, 0), (width,)+(0,)*(width-1))


if __name__ == "__main__":
    unittest.main()
