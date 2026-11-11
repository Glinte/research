import unittest

from temporal_transfer_audit import duration_series, first_positive_support, hankel_rank


class TemporalTransferTests(unittest.TestCase):
    def test_period_divisible_by_characteristic_keeps_full_rank(self):
        for prime in (2, 3, 5):
            for period in (prime, 2 * prime, prime ** 2):
                sequence = [int(t % period == 0) for t in range(2 * period + 1)]
                self.assertEqual(hankel_rank(sequence, period, 1, prime), period)

    def test_unknown_later_values_cannot_remove_the_delay_witness(self):
        sequence = [7, 0, 0, 0, 0, 3, 9, -2, 4, 8, 1]
        self.assertEqual(hankel_rank(sequence, 5, 1, 101), 5)
        sequence[0] = 0
        self.assertEqual(hankel_rank(sequence, 6, 0, 101), 6)

    def test_cancellation_is_allowed_but_dimension_is_charged(self):
        edges = [(0, 3, 1, 1), (0, 3, 1, -1),
                 (0, 1, 1, 1), (1, 2, 1, 1), (2, 3, 1, 1)]
        sequence = duration_series(4, edges, 0, 3, 8)
        self.assertEqual(sequence, [0, 0, 0, 1, 0, 0, 0, 0, 0])
        self.assertEqual(hankel_rank(sequence, 4, 0, 5), 4)

    def test_polynomial_delay_bounds_can_be_tight(self):
        cycle = [(0, 1, 7, 1), (1, 2, 7, 1), (2, 0, 7, 1)]
        self.assertEqual(first_positive_support(duration_series(3, cycle, 0, 0, 42)), 21)
        path = [(0, 1, 7, 1), (1, 2, 7, 1)]
        self.assertEqual(first_positive_support(duration_series(3, path, 0, 2, 28)), 14)

    def test_one_large_label_escapes_a_dimension_only_claim(self):
        sequence = duration_series(1, [(0, 0, 31, 1)], 0, 0, 62)
        self.assertEqual(first_positive_support(sequence), 31)
        self.assertEqual(hankel_rank(sequence, 31, 1, 2), 31)

    def test_zero_modulo_prime_is_not_a_valid_acceptance(self):
        sequence = duration_series(1, [(0, 0, 3, 2)], 0, 0, 12, prime=2)
        self.assertIsNone(first_positive_support(sequence))

    def test_insufficient_hankel_samples_are_rejected(self):
        with self.assertRaises(ValueError):
            hankel_rank([1, 0], 3, 1, 2)
        with self.assertRaises(ValueError):
            duration_series(1, [(0, 0, 0, 1)], 0, 0, 10)


if __name__ == "__main__":
    unittest.main()
