"""Run with python3 -m unittest -q test_sparse_trajectory."""

from fractions import Fraction
import unittest

from sparse_trajectory import (
    RationalCoordinate as R, chart_bound, check_chart, interpolate_chart,
)


class SparseTrajectoryTests(unittest.TestCase):
    def test_affine_mass_transfer_attains_the_positive_bound(self):
        for mass in range(1, 20):
            coordinates = (R(((1, 1), (0, -1))), R(((0, mass + 1), (1, -1))))
            states = [(j, mass - j) for j in range(mass + 1)]
            result = check_chart(coordinates, range(1, mass + 2), states, mass)
            self.assertEqual(result["capacity"], len(states))
            self.assertEqual(result["charge"], 1)

    def test_constant_functions_are_detected_before_counting_terms(self):
        zero = R(((2, 1), (2, -1)), ((0, 1), (7, 1)))
        constant = R(((0, 3), (1000, 3)), ((0, 1), (1000, 1)))
        self.assertEqual(zero.constant_value(), 0)
        self.assertEqual(constant.constant_value(), 3)
        self.assertEqual(chart_bound((constant, zero), 3)["capacity"], 1)
        with self.assertRaises(ValueError):
            check_chart((constant, zero), (1, 2), ((3, 0), (3, 0)), 3)

    def test_huge_degree_is_not_used_as_the_sparse_charge(self):
        function = R(((0, 1), (2 ** 100, 1)))
        self.assertEqual(function.support_charge(), 1)
        self.assertEqual(chart_bound((function,), 100)["capacity"], 101)

    def test_poles_and_removable_poles_are_not_sampled(self):
        function = R(((1, 1), (0, -1)), ((1, 1), (0, -1)))
        self.assertEqual(function.constant_value(), 1)
        with self.assertRaises(ValueError):
            function.value(1)
        self.assertEqual(function.value(2), 1)

    def test_nonconsecutive_parameters_and_rational_functions(self):
        coordinates = (R(((0, 12),), ((1, 1),)),
                       R(((1, 12), (0, -12)), ((1, 1),)))
        parameters = (1, 2, 3, 4, 6, 12)
        states = [(12 // t, 12 - 12 // t) for t in parameters]
        result = check_chart(coordinates, parameters, states, 12)
        self.assertEqual(result["charge"], 1)

    def test_zero_and_negative_parameters_require_the_right_model(self):
        coordinates = (R(((1, 1), (0, 2))), R(((1, -1), (0, 2))))
        parameters = (-2, -1, 0, 1, 2)
        states = [(j + 2, 2 - j) for j in parameters]
        with self.assertRaises(ValueError):
            check_chart(coordinates, parameters, states, 4)
        result = check_chart(coordinates, parameters, states, 4, "real")
        self.assertEqual(result["capacity"], 11)
        self.assertEqual(chart_bound(coordinates, 4, "nonnegative")["capacity"], 6)

    def test_invalid_claims_are_rejected(self):
        coordinates = (R(((1, 1),)),)
        for parameters, states, mass in [
            ((1, 1), ((1,), (2,)), 2),
            ((Fraction(1, 2),), ((Fraction(1, 2),),), 1),
            ((1,), ((2,),), 1),
            ((1,), ((1,),), 2),
        ]:
            with self.assertRaises(ValueError):
                check_chart(coordinates, parameters, states, mass)
        with self.assertRaises(ValueError):
            R(((0, 1),), ())
        with self.assertRaises(ValueError):
            R(((-1, 1),))

    def test_interpolation_can_change_gate_branches(self):
        from snaperz import sweep
        state = (4, 0, 0, 0)
        states = []
        for _ in range(6):
            states.append(state)
            state = sweep(state)
        coordinates = interpolate_chart(states)
        result = check_chart(coordinates, range(1, 7), states, 4)
        self.assertEqual(result["samples"], 6)
        self.assertGreaterEqual(result["capacity"], 6)


if __name__ == "__main__":
    unittest.main()
