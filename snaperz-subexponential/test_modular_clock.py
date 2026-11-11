from fractions import Fraction
from math import ceil, floor
import unittest

from modular_clock_audit import (
    audit_width, head_lap, longest_two_increment_window, short_two_floor_head,
)


class ModularClockTests(unittest.TestCase):
    def test_sliding_window_matches_exhaustive_intervals(self):
        from itertools import product
        for size in range(1, 7):
            for increments in product((-1, 1, 3), repeat=size - 1):
                values = [0]
                for increment in increments:
                    values.append(values[-1] + increment)
                for cap in (1, 3, size):
                    expected = max(j - i for i in range(size) for j in range(i + 1, size + 1)
                                   if j - i <= cap and len(set(increments[i:j - 1])) <= 2)
                    self.assertEqual(longest_two_increment_window(values, cap), expected)

    def test_negative_floor_slope_is_not_truncated_toward_zero(self):
        slope = Fraction(-7, 3)
        increments = {floor(slope * (t + 1)) - floor(slope * t) for t in range(-10, 10)}
        self.assertEqual(increments, {floor(slope), ceil(slope)})

    def test_canonical_head_bound_is_attained_in_a_cyclic_window(self):
        for width in range(3, 15):
            result = audit_width(width)
            self.assertEqual(result["maximum_two_increment_window_samples"], width + 2)

    def test_two_floor_extension_has_an_exact_canonical_failure(self):
        for width in (3, 4):
            heads = head_lap(width)
            self.assertEqual([short_two_floor_head(width, t) for t in range(len(heads))], heads)
        heads = head_lap(5)
        self.assertEqual((short_two_floor_head(5, 7), heads[7]), (5, 4))
        self.assertEqual(len(heads), 13)

    def test_huge_modulus_does_not_change_the_two_increment_property(self):
        modulus = 10 ** 100 + 7
        times = range(-3, 4)
        values = [1 + ((1 - t) % modulus) for t in times]
        self.assertEqual({b - a for a, b in zip(values, values[1:])}, {-1, modulus - 1})

    def test_unsupported_width_and_empty_windows_are_rejected(self):
        with self.assertRaises(ValueError):
            head_lap(2)
        with self.assertRaises(ValueError):
            longest_two_increment_window([], 1)


if __name__ == "__main__":
    unittest.main()
