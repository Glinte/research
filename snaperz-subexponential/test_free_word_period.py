import unittest

from free_word_period import (
    ArithmeticWork, WorkLimit, minimum_matrix_rank,
    period_rank_certificate, shared_rank_certificate,
)


class FreeWordPeriodTests(unittest.TestCase):
    def test_large_supplied_period_certificates(self):
        for period, dimension in ((439822, 109955), (1125011, 470), (228794, 960)):
            cert = period_rank_certificate(period)
            self.assertEqual(cert['least_mod_three_matrix_dimension'], dimension)
            self.assertEqual(cert['actual_word_encoding_rank_at_least'], dimension-1)
            product = 1
            for prime, exponent in cert['prime_factorization']:
                product *= prime**exponent
            self.assertEqual(product, period)
            for order in cert['prime_power_orders']:
                self.assertEqual(pow(3, order['order'], order['modulus']), 1)
                for witness in order['proper_power_witnesses']:
                    self.assertNotEqual(witness['residue'], 1)

    def test_small_and_unipotent_requirements(self):
        for period, rank in ((1, 0), (2, 1), (3, 2), (4, 2), (5, 4),
                             (6, 2), (8, 2), (9, 4), (12, 4), (15, 6),
                             (18, 4), (27, 10), (90, 8)):
            self.assertEqual(period_rank_certificate(period)[
                'least_mod_three_matrix_dimension'], rank)

    def test_partition_can_combine_three_incomparable_degrees(self):
        # Pairwise grouping would miss the saving 30 < 6+10+15.
        rank, witness = minimum_matrix_rank((6, 10, 15), 0, ArithmeticWork())
        self.assertEqual(rank, 30)
        self.assertEqual(witness, ((7, 30, 1),))

    def test_joint_bound_does_not_promote_inconclusive_group_test(self):
        self.assertIsNone(shared_rank_certificate(6)['conjugacy_encoding_rank_at_least'])
        cert = shared_rank_certificate(50)
        rank, n = cert['conjugacy_encoding_rank_at_least'], cert['catalan_states']
        self.assertGreater(rank*rank, n-2)
        self.assertLessEqual((rank-1)**2, n-2)
        self.assertEqual(cert['canonical_orbit_sweeps'], 0)

    def test_caps_and_invalid_inputs_fail_explicitly(self):
        with self.assertRaises(WorkLimit):
            period_rank_certificate(439822, cap=1)
        with self.assertRaises(WorkLimit):
            minimum_matrix_rank((1,)*13, 0, ArithmeticWork())
        for invalid in (0, -1, True, 3.0):
            with self.assertRaises(ValueError):
                period_rank_certificate(invalid)

    def test_exhaustive_small_matrix_orders(self):
        from free_word_period_audit import matrix_controls
        result = matrix_controls()
        self.assertEqual(result['invertible_matrices'], 11282)
        self.assertEqual(result['exact_dimension_comparisons'], 400)

    def test_word_models_markers_and_infinite_order_control(self):
        from free_word_period_audit import word_controls
        result = word_controls(max_width=4)
        self.assertEqual(result['marker_input_pairs'], 289)
        self.assertEqual(result['marker_input_words'], 161)
        self.assertEqual(len(result['infinite_order_control_after_five_steps']), 11)


if __name__ == '__main__':
    unittest.main()
