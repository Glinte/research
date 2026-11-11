from collections import Counter
from fractions import Fraction
from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from bulk_stationary import (flux, forward_window, gate, iid_image_marginal,
                             inverse_window, stationary_statistics)


def compositions(mass, width):
    if width == 1:
        yield (mass,)
    else:
        for a in range(mass + 1):
            for tail in compositions(mass - a, width - 1):
                yield (a,) + tail


class BulkStationaryTests(unittest.TestCase):
    def test_bulk_rule_against_independent_gates(self):
        for width in range(3, 8):
            for mass in range(9):
                for x in compositions(mass, width):
                    self.assertEqual(inverse_window(x.__getitem__, 1, width - 2),
                                     inverse_sweep(x)[1:-1])

    def test_exact_cylinder_coefficients(self):
        # Product invariance as an integer coefficient identity, with no
        # geometric truncation or Monte Carlo tolerance.
        for width in range(1, 5):
            for mass in range(9):
                counts = Counter(inverse_window(x.__getitem__, 1, width)
                                 for x in compositions(mass, width + 2))
                expected = {y: mass - total + 1 for total in range(mass + 1)
                            for y in compositions(total, width)}
                self.assertEqual(counts, expected)

    def test_mass_shell_flux_moments(self):
        for mass in range(101):
            values = [flux(a, mass - a) for a in range(mass + 1)]
            self.assertEqual(sum(values), 0)
            self.assertEqual(sum(f * f for f in values), mass * (mass - 1))
        s = stationary_statistics(Fraction(1, 2))
        self.assertEqual(s['mean_occupancy'], 1)
        self.assertEqual(s['flux_variance'], 1)
        self.assertEqual(s['negative_flux_probability'], Fraction(1, 4))
        self.assertEqual(s['positive_flux_probability'], Fraction(1, 8))

    def test_reset_and_two_sided_inverse(self):
        for carrier in range(20):
            _, c = gate(carrier, 0)
            _, c = gate(c, 0)
            self.assertEqual(c, 0)
        for middle in product(range(4), repeat=6):
            data = dict(enumerate((0, 0, 0) + middle + (0, 0, 0)))
            read = lambda i: data.get(i, 0)
            forward = lambda i: forward_window(read, i, i)[0]
            inverse = lambda i: inverse_window(read, i, i)[0]
            self.assertEqual(inverse_window(forward, 2, 9),
                             tuple(read(i) for i in range(2, 10)))
            self.assertEqual(forward_window(inverse, 2, 9),
                             tuple(read(i) for i in range(2, 10)))
        with self.assertRaises(RuntimeError):
            forward_window(lambda i: 1, 0, 0, scan_cap=8)

    def test_non_geometric_controls(self):
        self.assertEqual(iid_image_marginal([0, Fraction(2, 5), Fraction(3, 5)]),
                         {1: Fraction(2, 5), 2: Fraction(3, 5)})
        self.assertEqual(iid_image_marginal([1]), {0: 1})
        image = iid_image_marginal([Fraction(1, 2), Fraction(1, 2)])
        self.assertEqual(image[0], Fraction(5, 8))
        self.assertEqual(image[2], Fraction(1, 8))


if __name__ == '__main__':
    unittest.main()
