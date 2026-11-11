import unittest

from algebraic_matrix_core import (
    ExpansionLimit, alternating_core_bound, implicit_three_point_control,
    jordan_excludes, projective_normalize, shared_matrix_core_bound,
    simplex_apply, simplex_point, symmetric_power,
)
from algebraic_matrix_core_audit import (
    factorial_controls, nonperiodic_control, simplex_controls, symmetric_controls,
)


class AlgebraicMatrixCoreTests(unittest.TestCase):
    def test_symbolic_factorial_inequality_and_boundary(self):
        self.assertEqual(factorial_controls()['literal_factorial_comparisons'], 43120)
        self.assertIsNone(alternating_core_bound(73)['matrix_degree_at_least'])
        self.assertEqual(alternating_core_bound(74)['matrix_degree_at_least'], 73)

    def test_group_test_is_only_sufficient(self):
        for width in (6, 16):
            result = shared_matrix_core_bound(width)
            self.assertEqual(result['status'], 'sufficient_group_test_inconclusive')
            self.assertIsNone(result['matrix_degree_at_least'])
        self.assertIsNone(shared_matrix_core_bound(5)['matrix_degree_at_least'])
        for width in (7, 11, 50, 69):
            result = shared_matrix_core_bound(width)
            self.assertEqual(result['matrix_degree_at_least'], result['catalan_states']-1)
            self.assertFalse(result['canonical_period_computed'])

    def test_sharp_projective_model_with_infinite_order_matrices(self):
        result = simplex_controls(6)
        self.assertEqual(result['catalan_states_constructed'], 193)
        self.assertEqual(result['scaled_projective_endpoint_checks'], 386)
        self.assertEqual(result['arbitrary_vector_composition_checks'], 180)
        self.assertEqual(result['supplied_five_cycle_scalar_power'], 32)
        self.assertEqual(result['canonical_periods_computed'], 0)

    def test_implicit_features_can_be_huge_when_the_group_is_small(self):
        result = symmetric_controls()
        self.assertEqual(result['matrix_product_checks'], 144)
        self.assertEqual(result['veronese_evaluation_checks'], 144)
        implicit = result['huge_implicit_control']
        self.assertEqual(implicit['matrix_degree'], 2)
        self.assertEqual(implicit['symmetric_feature_dimension'], 10**12+2)
        self.assertEqual(implicit['feature_coordinates_materialized'], 0)

    def test_nonperiodic_latent_clock_is_outside_the_contract(self):
        result = nonperiodic_control()
        self.assertTrue(result['period_is_supplied'])
        self.assertFalse(result['finite_latent_orbit'])
        self.assertFalse(result['snaperz_period_discovered'])

    def test_input_rejection_and_expansion_cap_are_not_obstructions(self):
        for args in ((4, 1), (74, 0), (True, 2), (74, 1.5)):
            with self.assertRaises(ValueError):
                jordan_excludes(*args)
        with self.assertRaises(ValueError):
            simplex_point(3, 3)
        with self.assertRaises(ValueError):
            simplex_apply((0, 0), (1,))
        with self.assertRaises(ValueError):
            projective_normalize((0, 0))
        with self.assertRaises(ValueError):
            implicit_three_point_control(0)
        with self.assertRaises(ExpansionLimit):
            symmetric_power(((1, 0), (0, 1)), 10**12+1)


if __name__ == '__main__':
    unittest.main()
