from fractions import Fraction
import unittest

from algebraic_membership import SynthesisLimit, generic_automaton
from approximate_potential import (
    compile_rounded_potential, cycle_constant, nearest_integer, pair_loss_floor,
    rounding_certificate, solve_rounded_family,
)
from approximate_potential_audit import (
    cycle_checks, direct_cycle_readouts, membership_without_count_control,
    paid_model_control, pair_dual_control, sharpness_control,
)
from potential_counter import constant_model, unary_occupancy_family


class ApproximatePotentialTests(unittest.TestCase):
    def test_independent_cycle_energy_and_integer_bounds(self):
        result = cycle_checks(80)
        self.assertGreater(result['mixed_cycle_cases'], 30)
        self.assertGreaterEqual(result['certified_cases'], 40)

    def test_foreign_cycle_error_is_part_of_the_certificate(self):
        # Exact root clock, but a nonconstant foreign-cycle potential.
        values = [0, -1, 0, 1, 0]
        row = direct_cycle_readouts([2, 3], values, [0, 1, 1, 0, 0])
        self.assertEqual(row['period'], 2)
        self.assertNotEqual(row['visits'], row['true_visits'])
        cert = rounding_certificate(5, row['loss'], {'visits': row['visits']})
        self.assertFalse(cert['all_certified'])

    def test_sharp_constant_and_strict_rounding_boundaries(self):
        for period in (2, 3, 9, 30):
            for delta in (Fraction(49, 100), Fraction(1, 2), 1, -1):
                row = sharpness_control(period, delta)
                self.assertEqual(row['certified'], abs(delta) < Fraction(1, 2))
        # The readout-dependent rule can pass beyond the uniform 1/4 bound.
        cert = rounding_certificate(2, 1, {'integer': 4})
        self.assertFalse(cert['uniform_half_unit_bound'])
        self.assertTrue(cert['all_certified'])
        self.assertEqual(nearest_integer(Fraction(-3, 2)), -1)

    def test_actual_snaperz_positive_loss_certificates(self):
        for width in (1, 2, 4, 8):
            row = paid_model_control(width)
            self.assertTrue(row['rounding_certificate']['all_certified'])
            if width > 1:
                self.assertGreater(row['loss'], 0)
            self.assertGreater(row['constructor_work']['orbit_sweeps'], 0)

    def test_synthesis_with_positive_minimum_and_inconclusive_failure(self):
        row = paid_model_control(4, synthesize=True)
        self.assertGreater(row['loss'], 0)
        self.assertEqual(row['counts']['period'], 6)
        failed = solve_rounded_family(4, unary_occupancy_family(4))
        self.assertEqual(failed['status'], 'inconclusive')
        self.assertIsNone(failed['canonical_counts'])
        self.assertEqual(failed['exact_synthesis']['status'], 'infeasible_in_family')

    def test_exact_threshold_membership_does_not_certify_count_sum(self):
        row = membership_without_count_control()
        self.assertTrue(row['membership_certified'])
        self.assertFalse(row['counts_certified'])
        self.assertNotEqual(row['period_readout'], row['true_period'])
        self.assertEqual(row['comparison_states'], 14)

    def test_pair_dual_identity_and_all_width_loss_floor(self):
        row = pair_dual_control(16)
        self.assertEqual(row['dual_residual_sum'], -4)
        for width in (16, 17, 18, 32, 130, 1024):
            floor = pair_loss_floor(width)
            self.assertEqual(floor['loss_lower_bound'], Fraction(8, 8*width+18950359))
            self.assertTrue(floor['excludes_rounding_certificate'])
            self.assertTrue(floor['excludes_membership_certificate'])
            self.assertEqual(floor['constructor_orbit_sweeps'], 0)
        for width in (0, 15, 19):
            with self.assertRaises(ValueError):
                pair_loss_floor(width)

    def test_exact_inputs_caps_and_no_average_loss_shortcut(self):
        self.assertEqual(cycle_constant(1), 0)
        for value in (0, -1, True):
            with self.assertRaises(ValueError):
                cycle_constant(value)
        with self.assertRaises(ValueError):
            rounding_certificate(5, -1, {'p': 1})
        with self.assertRaises(ValueError):
            rounding_certificate(5, 0.0, {'p': 1})
        with self.assertRaises(ValueError):
            rounding_certificate(5, 0, {})
        with self.assertRaises(ValueError):
            compile_rounded_potential(3, generic_automaton(2))
        with self.assertRaises(SynthesisLimit):
            compile_rounded_potential(4, constant_model(), max_updates=1)
        result = compile_rounded_potential(16, constant_model())
        self.assertEqual(result['potential']['loss'], 2)
        self.assertFalse(result['counts_certified'])
        self.assertIsNone(result['canonical_counts'])


if __name__ == '__main__':
    unittest.main()
