"""Independent gate/erasure checks for the uniform support-factor proof."""

from itertools import accumulate, product
import unittest

from cubic_boolean_invariants import root_patterns, second_color
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep
from support_factor_audit import finite_domain_audit, graph_certificate
from support_factor_obstruction import (JOINT_SUPPORT_PREFIXES,
                                       controlled_completion, controlled_path,
                                       forcing_witnesses, leading_run, support)
from template_synthesis import prefix_color


class SupportFactorTests(unittest.TestCase):
    def test_completions_are_catalan_erodible_and_advance_the_first_hole(self):
        classifier = ErasureClassifier()
        for n in range(1, 11):
            for tail in product((0, 1), repeat=n - 1):
                mask = (1,) + tail
                state = controlled_completion(mask)
                self.assertEqual(support(state), mask)
                self.assertEqual(sum(state), n)
                self.assertTrue(all(total >= i for i, total in
                                    enumerate(accumulate(state), 1)))
                self.assertEqual(classifier.classify(state)[0], 0)
                if leading_run(mask) < n:
                    self.assertEqual(leading_run(sweep(state)), leading_run(mask) + 1)
                if n >= 4:
                    self.assertEqual(root_patterns(state), mask[:4] in JOINT_SUPPORT_PREFIXES)

    def test_controlled_paths_have_exact_length_and_preserve_joint_colors(self):
        for n in range(1, 9):
            for tail in product((0, 1), repeat=n - 1):
                mask = (1,) + tail
                path = controlled_path(mask)
                self.assertEqual(path[0], mask)
                self.assertEqual(path[-1], (1,) * n)
                self.assertEqual(len(path) - 1, n - leading_run(mask))
                if n >= 4 and mask[:4] in JOINT_SUPPORT_PREFIXES:
                    for item in path:
                        x = controlled_completion(item)
                        self.assertEqual(prefix_color(x[:3]), 0)
                        self.assertEqual(second_color(x), 0)

    def test_coprime_forcing_witnesses_and_large_linear_constructions(self):
        classifier = ErasureClassifier()
        for joint, minimum in ((False, 3), (True, 5)):
            for n in (*range(minimum, 11), 100, 1000):
                a, b = forcing_witnesses(n, joint)
                self.assertEqual((leading_run(a), leading_run(b)), (2, minimum))
                for state in (a, b):
                    self.assertEqual(leading_run(sweep(state)), 1)
                    if n <= 10:
                        self.assertEqual(classifier.classify(state)[0], 0)
                    if joint:
                        self.assertEqual(prefix_color(state[:3]), 0)
                        self.assertEqual(second_color(state), 0)
        for mask in ((1,) + (0,) * 999, (1,) * 998 + (0, 0),
                     (1, 0, 1, 0) * 250):
            state = controlled_completion(mask)
            self.assertEqual(support(state), mask)
            self.assertEqual(sum(state), len(mask))
            self.assertEqual(leading_run(sweep(state)), leading_run(mask) + 1)

    def test_small_width_exceptions_have_nonconstant_two_cycle_factors(self):
        for domain in (list(states(2)), [x for x in states(4) if root_patterns(x)]):
            self.assertEqual({leading_run(x) % 2 for x in domain}, {0, 1})
            classifier = ErasureClassifier()
            for x in domain:
                self.assertEqual(classifier.classify(x)[0], 0)
                self.assertNotEqual(leading_run(x) % 2, leading_run(sweep(x)) % 2)

    def test_validation(self):
        for bad in ((), (0,), (1, 2), (1, -1)):
            with self.assertRaises(ValueError):
                controlled_completion(bad)
        for n, joint in ((2, False), (4, True)):
            with self.assertRaises(ValueError):
                forcing_witnesses(n, joint)

    def test_actual_domain_support_graphs_and_their_periods(self):
        audit = finite_domain_audit(8)
        self.assertEqual(audit['catalan_states_enumerated'], 2055)
        for row in audit['widths']:
            n = row['width']
            self.assertEqual(row['erodible_graph']['cycle_length_gcd'], 2 if n == 2 else 1)
            if n >= 4:
                self.assertEqual(row['joint_erodible_graph']['cycle_length_gcd'], 2 if n == 4 else 1)
        self.assertEqual(graph_certificate({0: {1}, 1: {0}})['cycle_length_gcd'], 2)
        self.assertEqual(graph_certificate({0: {0, 1}, 1: {0}})['cycle_length_gcd'], 1)
        with self.assertRaises(ValueError):
            graph_certificate({0: {0}, 1: {1}})


if __name__ == '__main__':
    unittest.main()
