import unittest

from polynomial_group_audit import (
    arithmetic_controls, encoded_controls, gate_controls, jacobian_controls, off_domain_controls,
)
from polynomial_group_model import (
    active_jacobian_block, alternating_dimension_bound, factorial_v3,
    minkowski_three, polynomial_lift, shared_polynomial_bound,
)


class PolynomialGroupTests(unittest.TestCase):
    def test_independent_integer_bounds(self):
        result = arithmetic_controls()
        self.assertEqual(result['minimal_dimension_bounds'], 508)
        self.assertEqual(result['independent_minkowski_sums'], 1025)
        self.assertEqual(alternating_dimension_bound(42)['rational_dimension_at_least'], 28)

    def test_certified_widths_and_explicit_number_field_cost(self):
        self.assertEqual(shared_polynomial_bound(5)['coordinates_at_least'], 28)
        self.assertEqual(shared_polynomial_bound(5, 3)['coordinates_at_least'], 10)
        self.assertIsNone(shared_polynomial_bound(16)['coordinates_at_least'])
        for width in (7, 11, 25, 50, 69):
            row = shared_polynomial_bound(width)
            self.assertTrue(row['alternating_containment_certified'])
            self.assertGreater(row['coordinates_at_least'], 2 * width)
            self.assertEqual(row['canonical_sweeps'], 0)

    def test_gate_extension_on_every_bounded_integer_pair(self):
        record = gate_controls()
        self.assertEqual(record['forward_and_inverse_checks'], 2 * record['integer_pairs'])

    def test_all_encoded_updates_and_inverses(self):
        rows = encoded_controls(7)
        self.assertEqual(sum(row['catalan_states'] for row in rows), 625)
        self.assertEqual(sum(row['encoded_update_checks'] for row in rows), 2500)

    def test_global_inverse_off_the_finite_encoded_set(self):
        self.assertEqual(off_domain_controls()['two_sided_inverse_checks'], 12)

    def test_differentiated_circuits_prove_infinite_order(self):
        rows = jacobian_controls(6)
        self.assertEqual(len(rows), 10)
        self.assertTrue(all(row['infinite_order_certified'] for row in rows if not row['tail']))
        # Width two has an actual two-cycle, despite its infinite-order lift.
        root, zero = (2, 0), (0, 0)
        first = polynomial_lift(root, zero)
        self.assertEqual(first, ((1, 1), zero))
        self.assertEqual(polynomial_lift(*first), (root, zero))
        self.assertEqual(active_jacobian_block(2)['trace'], -1)

    def test_invalid_inputs(self):
        for value in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                factorial_v3(value)
            with self.assertRaises(ValueError):
                minkowski_three(value)
        with self.assertRaises(ValueError):
            alternating_dimension_bound(4)
        with self.assertRaises(ValueError):
            shared_polynomial_bound(5, 0)
        with self.assertRaises(ValueError):
            polynomial_lift((1,), (0, 0))
        with self.assertRaises(ValueError):
            polynomial_lift((), ())


if __name__ == '__main__':
    unittest.main()
