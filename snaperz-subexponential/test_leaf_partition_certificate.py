import random
import unittest

from countable_membership import count_box
from leaf_partition_certificate import (BoxSampler, carrier_after, eventual_leaves,
                                        leaf_boxes, leaf_id, pad_input)
from snaperz import states, sweep
from sixteen_section import is_catalan
from test_countable_membership import random_tree


class LeafPartitionTests(unittest.TestCase):
    def test_eventual_leaf_feasibility(self):
        rng = random.Random(20261108)
        for _ in range(30):
            tree = random_tree(rng, 4)
            result = eventual_leaves(tree)
            expected = {row['leaf'] for row in result['feasible_leaves']}
            for n in range(result['stable_from_width'], result['stable_from_width']+3):
                actual = {i for i, box in leaf_boxes(tree, n).items() if count_box(box)['states']}
                self.assertEqual(actual, expected)

    def test_padding_identity_on_complete_small_domains(self):
        outputs = ((0, 2), (2, 0), (1, 1))
        for n in range(2, 8):
            for state in states(n):
                after = sweep(state)
                for cut in range(n):
                    carrier = carrier_after(state, cut)
                    if carrier > 2:
                        continue
                    for pairs in (1, 2):
                        padded = pad_input(state, cut, pairs)
                        self.assertTrue(is_catalan(padded))
                        self.assertEqual(sweep(padded), after[:cut]+outputs[carrier]*pairs+after[cut:])

    def test_leaf_sampling_respects_exact_region(self):
        rng = random.Random(13)
        tree = random_tree(rng, 5)
        for n in (5, 9, 17):
            total = 0
            for i, box in leaf_boxes(tree, n).items():
                sampler = BoxSampler(box)
                self.assertEqual(sampler.size, count_box(box)['states'])
                total += sampler.size
                if sampler.size:
                    for _ in range(4):
                        sample = sampler.sample(rng)
                        self.assertTrue(is_catalan(sample))
                        self.assertEqual(leaf_id(tree, sample), i)


if __name__ == '__main__':
    unittest.main()
