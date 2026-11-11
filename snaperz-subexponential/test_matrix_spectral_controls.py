"""Verify the positive spectral encoding and its distinction from conjugacy."""

from itertools import product
import unittest

from matrix_spectral_controls import (characteristic, color_characteristic, color_matrix,
                                      identity, literal_color_product, multiply,
                                      rank_minus_identity, spectral_block, trace, transvection)
from snaperz import states, sweep
from template_synthesis import prefix_color


class SpectralControlTests(unittest.TestCase):
    def test_block_identity_and_characteristic_over_integers(self):
        for f, g, h in product((-2, 0, 1, 3), repeat=3):
            actual = identity(4)
            for i, j, value in ((0, 1, f), (1, 2, g), (2, 3, h), (3, 0, 1)):
                actual = multiply(actual, transvection(4, i, j, value))
            self.assertEqual(actual, spectral_block(f, g, h))
            self.assertEqual(characteristic(actual), (1, -4 - f*g*h, 6, -4, 1))

    def test_local_factors_recover_known_color_and_preserve_spectrum(self):
        for n in range(3, 7):
            for state in states(n):
                matrix = color_matrix(state)
                self.assertEqual(literal_color_product(state), matrix)
                self.assertEqual(trace(matrix), 12 + prefix_color(state[:3]))
                self.assertEqual(color_characteristic(state), color_characteristic(sweep(state)))
        self.assertEqual({trace(color_matrix(x)) for x in states(4)}, {12, 13})

    def test_equal_spectra_do_not_imply_conjugacy(self):
        before = (1, 1, 1)
        after = sweep(before)
        a, b = color_matrix(before), color_matrix(after)
        self.assertEqual(characteristic(a), characteristic(b))
        self.assertNotEqual(rank_minus_identity(a), rank_minus_identity(b))


if __name__ == "__main__":
    unittest.main()
