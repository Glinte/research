import unittest

from free_word_period import WorkLimit
from word_endomorphism_periods import (
    actual_word_rank_certificate, period_envelope, shared_word_rank_certificate,
)


class WordEndomorphismTests(unittest.TestCase):
    def test_canonical_and_composite_certificates(self):
        for period, rank in ((1, 0), (2, 1), (5, 4), (6, 2), (8, 4),
                             (12, 4), (15, 6), (30, 6), (210, 12),
                             (466, 232), (201661, 201660),
                             (439822, 219910), (1125011, 3538)):
            cert = actual_word_rank_certificate(period)
            self.assertEqual(cert['actual_word_rank_at_least'], rank)
            self.assertFalse(cert['applies_to_conjugacy_classes'])
            self.assertFalse(cert['free_group_realization_constructed'])
            self.assertEqual(cert['canonical_orbit_sweeps'], 0)

    def test_independent_divisor_optimization(self):
        from word_endomorphism_audit import cyclotomic_controls
        result = cyclotomic_controls()
        self.assertEqual(result['independent_rank_comparisons'], 256)

    def test_erasing_substitutions_and_transients(self):
        from word_endomorphism_audit import word_controls
        result = word_controls()
        self.assertEqual(result['word_map_pairs'], 4025)
        self.assertGreater(result['transient_pairs'], 0)
        self.assertEqual(len(result['erasing_cyclic_models']), 14)
        self.assertEqual(result['shared_generator_checks'], 122)

    def test_nonperiodic_and_composite_scope(self):
        from word_endomorphism_audit import scope_controls
        result = scope_controls()
        self.assertEqual(result['composite_word_period'], 15)
        self.assertFalse(result['decoder_finds_snaperz_period'])
        self.assertFalse(result['giant_bound_materialized'])

    def test_shared_bound_retains_group_certificate_scope(self):
        self.assertIsNone(shared_word_rank_certificate(6)['actual_word_rank_at_least'])
        # The group is certified at width five, but its degree is below
        # the deliberately selected large-degree Jordan threshold.
        self.assertIsNone(shared_word_rank_certificate(5)['actual_word_rank_at_least'])
        cert = shared_word_rank_certificate(50)
        self.assertEqual(cert['actual_word_rank_at_least'], cert['catalan_states']-1)

    def test_explicit_caps_and_symbolic_envelope(self):
        with self.assertRaises(WorkLimit):
            actual_word_rank_certificate(439822, cap=1)
        for invalid in (0, -1, True, 2.0):
            with self.assertRaises(ValueError):
                actual_word_rank_certificate(invalid)
        for invalid in (-1, True, 2.0):
            with self.assertRaises(ValueError):
                period_envelope(invalid)
        self.assertEqual(period_envelope(0)['log2_period_at_most'], 0)
        bound = period_envelope(10**100)
        self.assertFalse(bound['period_bound_materialized'])
        self.assertLess(bound['log2_period_at_most'].bit_length(), 200)


if __name__ == '__main__':
    unittest.main()
