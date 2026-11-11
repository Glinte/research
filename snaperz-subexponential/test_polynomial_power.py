from fractions import Fraction
import unittest

from polynomial_power_audit import (
    bound_controls, gate_polynomial_controls, invariant_plane_controls,
    permutation_controls, restricted_iterate_controls, scope_controls,
)
from polynomial_power_obstruction import (
    PowerAuditLimit, ambient_power_bound, pair_polynomials, scalar_certificate,
    symbolic_line_trace, univariate,
)


class PolynomialPowerTests(unittest.TestCase):
    def test_every_small_real_permutation_and_interpolation(self):
        record = permutation_controls()
        self.assertEqual(record['finite_permutations'], 152)
        self.assertEqual(record['noninvolutions'], 110)
        self.assertEqual(record['involutions'], 42)
        self.assertEqual(record['exact_iterate_degree_checks'], 660)

    def test_symbolic_gate_restrictions_match_actual_extension(self):
        record = gate_polynomial_controls()
        self.assertEqual(record['exact_gate_value_checks'], 456)
        self.assertEqual(record['leading_coefficient_checks'], 114)

    def test_actual_symbolic_powers_and_terminal_sums(self):
        rows = restricted_iterate_controls()
        self.assertEqual(rows[0]['expanded_line_checks'][-1]['second_degree'], 375)
        self.assertEqual(rows[2]['expanded_line_checks'][-1]['second_degree'], 405)

    def test_invariant_plane_of_the_full_vector_lift(self):
        record = invariant_plane_controls(6)
        self.assertEqual(record['full_vector_lift_calls'], 40)

    def test_involutions_and_finite_domain_queries_escape(self):
        record = scope_controls()
        self.assertTrue(record['global_square_identity_checked'])
        self.assertEqual(record['finite_domain_period'], 3)
        self.assertEqual(record['rational_three_cycle_ambient_degrees'], [4, 8, 16, 32])
        self.assertEqual(record['finite_field_states_checked'], 9)
        self.assertTrue(record['finite_field_global_sixth_power_identity'])
        self.assertFalse(record['snaperz_period_inferred'])

    def test_large_horizons_are_not_expanded_or_treated_as_periods(self):
        self.assertEqual(bound_controls()['small_integer_bound_checks'], 120)
        record = ambient_power_bound(50, 10**12)
        self.assertEqual(record['full_iterate_gates_at_least'], 6 * 10**12 + 6)
        self.assertFalse(record['canonical_period_computed'])

    def test_caps_and_invalid_certificates_are_not_conclusions(self):
        forward, backward = pair_polynomials(2)
        with self.assertRaises(PowerAuditLimit):
            symbolic_line_trace(forward, backward, 3, max_degree=20)
        with self.assertRaises(ValueError):
            scalar_certificate(univariate((0, 1)), univariate((0, 1)), (0, 1, 2), (1, 2, 0))
        for width, steps in ((1, 2), (True, 3), (2, 0), (2, Fraction(1, 2))):
            with self.assertRaises(ValueError):
                ambient_power_bound(width, steps)


if __name__ == '__main__':
    unittest.main()
