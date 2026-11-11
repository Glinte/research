from fractions import Fraction
import unittest

from pair_marginal_obstruction import (
    BASE_WIDTH, BOUNDED_DELTA, BOUNDED_DENOMINATOR, HORIZON, INTEGER_DELTA,
    INTEGER_TOTAL_DELTA, INTEGER_TOTAL_DENOMINATOR,
    canonical_cycle, cumulative_profile, direct_stationarity,
    histogram_residual, initial_history, lift_state, occupation_numerators,
    verify_pair_trade, verify_pair_trade_by_column_types, verify_seed,
)


class PairMarginalTests(unittest.TestCase):
    def test_seed_proves_the_cube_and_independent_block_interval(self):
        result = verify_seed()
        self.assertEqual(result['base_period'], 466)
        self.assertEqual(result['independent_sweeps'], 435)
        self.assertEqual(len(result['cube']), 8)
        self.assertEqual(result['profiles']['integer']['mass_removed'], 36)
        self.assertEqual(result['profiles']['bounded']['mass_removed'], Fraction(91544, 287))

    def test_integer_and_bounded_certificates_have_different_domains(self):
        integer = cumulative_profile(INTEGER_DELTA, 1)
        self.assertEqual({1-x for x in integer['removal_numerators']}, {0, 1, 2})
        bounded = cumulative_profile(BOUNDED_DELTA, BOUNDED_DENOMINATOR)
        self.assertEqual(bounded['minimum_weight'], 0)
        self.assertEqual(bounded['maximum_weight'], 1)
        self.assertTrue(any(x % BOUNDED_DENOMINATOR for x in bounded['removal_numerators']))

    def test_full_canonical_cycles_have_wrong_exact_stationary_totals(self):
        for n in (16, 17, 18):
            orbit = canonical_cycle(n)
            for delta, denominator, removed in (
                (INTEGER_DELTA, 1, 36),
                (BOUNDED_DELTA, BOUNDED_DENOMINATOR, Fraction(91544, 287)),
                (INTEGER_TOTAL_DELTA, INTEGER_TOTAL_DENOMINATOR, 316),
            ):
                weights = occupation_numerators(orbit, delta, denominator)
                direct_stationarity(orbit, weights)
                self.assertEqual(Fraction(sum(weights), denominator), len(orbit)-removed)
                self.assertEqual(weights[0], denominator)
                if denominator > 1:
                    self.assertLessEqual(max(weights), denominator)

    def test_terminal_parity_does_not_reject_the_integer_undercount(self):
        for n, removed_terminal in ((16, 0), (17, 36), (18, 18)):
            orbit = canonical_cycle(n)
            weights = occupation_numerators(orbit, INTEGER_DELTA, 1)
            true_terminal = sum(x[-1] for x in orbit)
            false_terminal = sum(w*x[-1] for x, w in zip(orbit, weights))
            self.assertEqual(true_terminal-false_terminal, removed_terminal)
            self.assertEqual(true_terminal % 2, false_terminal % 2)
            rescaled = occupation_numerators(orbit, INTEGER_TOTAL_DELTA, INTEGER_TOTAL_DENOMINATOR)
            self.assertGreater(min(rescaled), 0)
            self.assertLessEqual(max(rescaled), INTEGER_TOTAL_DENOMINATOR)
            self.assertEqual(Fraction(sum(rescaled), INTEGER_TOTAL_DENOMINATOR), len(orbit)-316)
            scaled_terminal = Fraction(sum(w*x[-1] for x, w in zip(orbit, rescaled)),
                                       INTEGER_TOTAL_DENOMINATOR)
            self.assertEqual(true_terminal-scaled_terminal, {16: 0, 17: 316, 18: 158}[n])
            self.assertEqual(true_terminal % 2, scaled_terminal % 2)
            if n == 16:
                bounded = occupation_numerators(orbit, BOUNDED_DELTA, BOUNDED_DENOMINATOR)
                self.assertEqual(sum(w*x[-1] for x, w in zip(orbit, bounded)),
                                 BOUNDED_DENOMINATOR*true_terminal)

    def test_lift_formula_against_every_sweep_of_larger_blocks(self):
        base = initial_history(BASE_WIDTH)
        for n in (32, 33, 34, 48, 49, 50, 64, 65, 66):
            actual = initial_history(n)
            self.assertEqual(actual, [lift_state(x, n, t) for t, x in enumerate(base)])
            verify_pair_trade(actual, INTEGER_DELTA)
            verify_pair_trade(actual, BOUNDED_DELTA)
            verify_pair_trade_by_column_types(actual, INTEGER_DELTA)
            verify_pair_trade_by_column_types(actual, BOUNDED_DELTA)

    def test_a_three_cell_observation_detects_the_cube(self):
        history = initial_history(BASE_WIDTH)
        residual = histogram_residual(history, INTEGER_DELTA, (2, 8, 11))
        self.assertEqual(residual[(2, 2, 0)], 1)
        self.assertEqual(len(residual), 8)

    def test_wrong_remainders_and_bad_certificates_are_not_accepted(self):
        history = initial_history(BASE_WIDTH)
        with self.assertRaises(ValueError):
            lift_state(history[1], 19, 1)
        with self.assertRaises(ValueError):
            verify_pair_trade(initial_history(19), BOUNDED_DELTA)
        with self.assertRaises(ValueError):
            cumulative_profile([(1, 1)], 1)
        corrupted = list(INTEGER_DELTA)
        corrupted[0] = (70, 1)
        with self.assertRaises(ValueError):
            verify_pair_trade(history, corrupted)

    def test_unmodified_orbit_is_a_control_and_bad_edges_fail(self):
        orbit = canonical_cycle(7)
        direct_stationarity(orbit, [1]*len(orbit))
        bad = list(orbit)
        bad[1], bad[2] = bad[2], bad[1]
        with self.assertRaises(ValueError):
            occupation_numerators(bad, INTEGER_DELTA, 1)
        with self.assertRaises(TimeoutError):
            canonical_cycle(16, cap=10)


if __name__ == '__main__':
    unittest.main()
