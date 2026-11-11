from itertools import product
from math import comb
import unittest

from algebraic_settling import (
    finite_horizon_control, nilpotent_index, noninvertible_control,
    settling_bounds, sharp_timer, shift_matrix,
)


class AlgebraicSettlingTests(unittest.TestCase):
    def test_positive_nilpotent_shift_attains_every_tested_dimension(self):
        for d in range(1, 13):
            row = sharp_timer(d)
            self.assertEqual(row['bounds']['positive_delay_limit'], d)
            self.assertEqual(row['bounds']['rational_rank_certificate']['ranks'],
                             list(range(d, -1, -1)) + [0])

    def test_sign_transient_survives_nonsingular_rational_exponents(self):
        for d in range(1, 13):
            row = sharp_timer(d, signed=True)
            self.assertEqual(row['bounds']['positive_delay_limit'], 0)
            self.assertEqual(row['bounds']['signed_delay_limit'], d)

    def test_mixed_stable_and_nilpotent_blocks(self):
        matrix = ((0, 1, 0), (0, 0, 0), (0, 0, 3))
        for binary in (False, True):
            row = nilpotent_index(matrix, binary)
            self.assertEqual(row['index'], 2)
            self.assertEqual(row['ranks'], [3, 2, 1, 1])
        self.assertEqual(settling_bounds(((3,),))['signed_delay_limit'], 0)
        self.assertEqual(settling_bounds(((2,),))['signed_delay_limit'], 1)

    def test_all_small_binary_affine_transients_against_the_matrix_bound(self):
        # This independently enumerates sign dynamics, with all constants
        # and starts. It does not infer preperiods from a finite output fit.
        cases = 0
        for d in range(1, 4):
            values = range(1 << d)
            for rows in product(values, repeat=d):
                matrix = tuple(tuple((row >> j) & 1 for j in range(d)) for row in rows)
                bound = nilpotent_index(matrix, binary=True)['index']
                linear = [sum(((row & x).bit_count() % 2) << i for i, row in enumerate(rows))
                          for x in values]
                actual_maximum = 0
                for bias in values:
                    for initial in values:
                        seen, state = {}, initial
                        while state not in seen:
                            seen[state] = len(seen)
                            state = linear[state] ^ bias
                        actual_maximum = max(actual_maximum, seen[state])
                        self.assertLessEqual(seen[state], bound)
                        cases += 1
                self.assertEqual(actual_maximum, bound)
        self.assertEqual(cases, 33032)

    def test_noninvertible_quadratic_updates_escape_the_automorphism_claim(self):
        for delay in range(1, 17):
            row = noninvertible_control(delay)
            self.assertEqual(row['decoder_total_degree'], delay)
            self.assertEqual(row['latent_dimension'], 2)

    def test_finite_horizon_fits_do_not_establish_permanent_settling(self):
        for horizon in range(1, 17):
            for delay in range(1, horizon + 1):
                row = finite_horizon_control(delay, horizon)
                self.assertEqual(row['value_at_horizon_plus_one'],
                                 (-1) ** (horizon - delay + 1) * comb(horizon, delay - 1))

    def test_validation_and_explicit_control_caps(self):
        for matrix in ((), ((1, 2),), ((1.0,),), ((True,),)):
            with self.assertRaises(ValueError):
                settling_bounds(matrix)
        for d in (0, True, 33):
            with self.assertRaises(ValueError):
                shift_matrix(d)
        for delay, horizon in ((0, 3), (4, 3), (1, 33)):
            with self.assertRaises(ValueError):
                finite_horizon_control(delay, horizon)
        with self.assertRaises(ValueError):
            noninvertible_control(33)


if __name__ == '__main__':
    unittest.main()
