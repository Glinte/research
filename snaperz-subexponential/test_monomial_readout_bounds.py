from fractions import Fraction
from itertools import product
import unittest

from linear_orbit_obstruction import factor_integer
from monomial_readout_bounds import (
    certificate, monomial_step, positive_marker, positive_prime_control,
    signed_controls, sign_marker,
)
from rational_readout_bounds import AuditLimit


class MonomialReadoutTests(unittest.TestCase):
    def test_canonical_prime_factors_and_exact_binary_orders(self):
        for period, positive, signed in ((466, 232, 29), (1874, 936, 117),
                                        (115318, 8236, 8236),
                                        (201661, 201660, 201660),
                                        (439822, 219910, 109955)):
            row = certificate(period)
            self.assertEqual(row['positive_dimension_floor'], positive)
            self.assertEqual(row['signed_dimension_floor'], signed)
            for order in row['odd_prime_order_certificates']:
                q, k = order['modulus'], order['order']
                self.assertEqual(factor_integer(q), {q: 1})
                self.assertEqual(pow(2, k, q), 1)
                for divisor in factor_integer(k):
                    self.assertNotEqual(pow(2, k // divisor, q), 1)

    def test_positive_control_updates_actual_rationals(self):
        for prime in (3, 5, 7):
            row = positive_prime_control(prime)
            self.assertEqual(row['dimension'], certificate(prime)['positive_dimension_floor'])
            self.assertEqual(row['largest_coordinate_numerator_or_denominator_bits'],
                             (1 << (2 * prime)) + 1)

    def test_signs_really_escape_the_positive_prime_bound(self):
        seven, four = signed_controls()
        self.assertEqual((seven['period'], seven['dimension']), (7, 3))
        self.assertLess(seven['dimension'], certificate(7)['positive_dimension_floor'])
        self.assertEqual(seven['dimension'], certificate(7)['signed_dimension_floor'])
        self.assertEqual((four['period'], four['dimension']), (4, 2))
        # Its negative constant matters: without it the all-positive state is fixed.
        self.assertEqual(monomial_step(four['initial'], four['matrix']), four['initial'])

    def test_all_affine_binary_orbits_in_dimensions_through_three(self):
        # Independent enumeration includes singular matrices, affine forcing,
        # transients, and every initial state. It checks the odd-prime lemma.
        checked = 0
        for d in range(1, 4):
            masks = range(1 << d)
            for rows in product(masks, repeat=d):
                linear = [sum(((row & x).bit_count() % 2) << i for i, row in enumerate(rows))
                          for x in masks]
                for bias in masks:
                    for initial in masks:
                        state, seen = initial, {}
                        while state not in seen:
                            seen[state] = len(seen)
                            state = linear[state] ^ bias
                        period = len(seen) - seen[state]
                        self.assertLessEqual(period, 1 << d)
                        self.assertLessEqual(certificate(period)['signed_dimension_floor'], d)
                        checked += 1
        self.assertEqual(checked, 33032)

    def test_constant_forcing_and_negative_powers_match_valuation_recurrence(self):
        matrix = ((-1, 2), (0, 1))
        constants = (Fraction(3), Fraction(-2))
        state = (Fraction(-2, 3), Fraction(3, 2))
        # A direct hand calculation exercises both a sign and a reciprocal.
        self.assertEqual(monomial_step(state, matrix, constants),
                         (Fraction(-81, 8), Fraction(-3)))
        self.assertEqual(monomial_step((2,), ((-1,),)), (Fraction(1, 2),))

    def test_marker_on_control_directions_at_varied_magnitudes(self):
        self.assertEqual(positive_marker((3, 2)), Fraction(2, 5))
        for d in range(2, 6):
            for magnitude in (Fraction(2), Fraction(1, 13), Fraction(19, 7)):
                for active in range(d):
                    state = tuple(magnitude if i == active else Fraction(1) for i in range(d))
                    self.assertEqual(positive_marker(state), int(active == 0))
                self.assertEqual(positive_marker((magnitude,) * d), 0)

    def test_validation_and_literal_control_caps(self):
        for period in (0, -1, True, 2.0):
            with self.assertRaises(ValueError):
                certificate(period)
        with self.assertRaises(AuditLimit):
            certificate(10**20)
        for prime, laps in ((11, 1), (7, 3), (True, 1), (3, 0)):
            with self.assertRaises(ValueError):
                positive_prime_control(prime, laps)
        for state, matrix in (((0,), ((1,),)), ((1,), ((1.0,),)), ((1,), ((1, 2),))):
            with self.assertRaises(ValueError):
                monomial_step(state, matrix)
        with self.assertRaises(ValueError):
            monomial_step((1,), ((1,),), (0,))
        with self.assertRaises(ZeroDivisionError):
            positive_marker((1, 1))
        with self.assertRaises(ValueError):
            sign_marker((2,), (1,))


if __name__ == '__main__':
    unittest.main()
