"""Check the learned formulas against actual dynamics and tower membership."""

from itertools import product
import unittest

from boundary_word_induction import Unsupported
from canonical_tower_restriction import decode
from cubic_boolean_invariants import (ANF, category_certificate, discover_basis, evaluate_anf, exhaustive_rank,
                                      joint_spectral_matrix, root_patterns, second_color)
from matrix_spectral_controls import characteristic, trace
from snaperz import states, sweep
from template_synthesis import prefix_color


class CubicInvariantTests(unittest.TestCase):
    def test_category_certificate_and_large_representatives(self):
        cases = category_certificate()
        self.assertGreater(len(cases), 100)
        for record in cases:
            prefix = record["prefix"]
            for large, right in product((4, 7, 1000), (0, 1, 20)):
                state = tuple(large if a == 4 else a for a in prefix) + (right,)
                self.assertEqual(second_color(state), second_color(sweep(state)))

    def test_known_tower_domain_and_joint_spectral_control(self):
        for n in range(4, 8):
            for state in states(n):
                expected = prefix_color(state[:3]) == second_color(state) == 0
                try:
                    decode(state)
                    actual = True
                except Unsupported:
                    actual = False
                self.assertEqual(expected, actual)
                self.assertEqual(root_patterns(state), actual)
                self.assertEqual(evaluate_anf(ANF["chi_and_not_eta"], state),
                                 prefix_color(state[:3]) * (1-second_color(state)))
        for state in ((4, 0, 0, 0), (1, 1, 2, 0), (1, 2, 1, 0), (1, 2, 2, 0, 0)):
            self.assertEqual(trace(joint_spectral_matrix(state)),
                             24 + prefix_color(state[:3]) + 2*second_color(state))
            self.assertEqual(characteristic(joint_spectral_matrix(state)),
                             characteristic(joint_spectral_matrix(sweep(state))))

    def test_finite_rank_uses_function_dimension_not_coefficient_nullity(self):
        record = exhaustive_rank(7)
        self.assertEqual(record["invariant_function_dimension"], 4)
        self.assertGreater(record["features"] - record["difference_rank"], 4)
        self.assertTrue(record["no_additional_invariant_in_this_class"])
        discovery = discover_basis(7)
        self.assertEqual(len(discovery["selected_nonconstant_functions"]), 3)
        for record in discovery["selected_nonconstant_functions"]:
            for state in states(7):
                key = str(prefix_color(state[:3])) + str(second_color(state))
                self.assertEqual(evaluate_anf(record["terms"], state), record["joint_color_truth_table"][key])


if __name__ == "__main__":
    unittest.main()
