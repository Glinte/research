from itertools import product
from math import lcm
import unittest

from mass_prefix import partial_sweep
from scalar_counter import streaming_count
from snaperz import states, sweep
from stopped_embedding import (
    BUFFERS, certify_buffers, embed, inner_state, literal_stopped_cycle,
    recover_count, validate_catalan,
)


class StoppedEmbeddingTests(unittest.TestCase):
    def test_constant_buffer_certificates(self):
        certificates = certify_buffers()
        self.assertEqual(sum(row['sweeps'] for row in certificates.values()), 15)
        self.assertEqual(sum(row['gates'] for row in certificates.values()), 71)
        for period, row in certificates.items():
            self.assertEqual(len(set(row['states'])), period)

    def test_whole_domain_one_step_identity_at_every_buffer_phase(self):
        for n in range(1, 8):
            for x in states(n):
                for period in BUFFERS:
                    for phase in range(period):
                        y = embed(x, period, phase)
                        self.assertEqual(validate_catalan(y), y)
                        expected = embed(sweep(x), period, phase + 1)
                        self.assertEqual(sweep(y), expected)
                        self.assertEqual(partial_sweep(y), expected)
                        self.assertEqual(y[-3], x[-1])

    def test_arbitrary_control_words_preserve_endpoint_clock_and_parity(self):
        for n in range(1, 5):
            for x in states(n):
                for word in product((False, True), repeat=5):
                    for period in BUFFERS:
                        original, lifted = x, embed(x, period)
                        original_visits = lifted_visits = 0
                        for stopped in word:
                            original_visits += original[-1]
                            lifted_visits += lifted[-3]
                            original = sweep(original)
                            lifted = (partial_sweep if stopped else sweep)(lifted)
                        self.assertEqual(inner_state(lifted, period), original)
                        self.assertEqual(lifted_visits, original_visits)
                        self.assertEqual(lifted, embed(original, period, len(word)))

    def test_period_and_parity_recovery_against_independent_counter(self):
        for n in range(1, 17):
            root = (n,) + (0,) * (n - 1)
            reference = streaming_count(n)
            measured = {}
            for period in BUFFERS:
                lifted = embed(root, period)
                measured[period] = literal_stopped_cycle(lifted, len(lifted) - 3)
                self.assertEqual(measured[period]['status'], 'returned')
                self.assertEqual(measured[period]['period'], lcm(period, reference['period']))
            result = recover_count(n, measured[4]['period'], measured[11]['period'],
                                   measured[11]['observed_parity'])
            self.assertEqual(result, {key: reference[key] for key in result})

    def test_two_buffers_remove_each_others_period_ambiguity(self):
        for period in range(1, 501):
            result = recover_count(2, lcm(4, period), lcm(11, period), 1)
            self.assertEqual(result['period'], period)
        # One buffer alone cannot distinguish these supplied inner periods.
        self.assertEqual(lcm(4, 1), lcm(4, 2))
        self.assertEqual(lcm(11, 1), lcm(11, 11))

    def test_the_zero_before_the_terminal_marker_is_essential(self):
        for period in BUFFERS:
            x = (2, 0)
            bad = BUFFERS[period] + x + (1, 0)
            validate_catalan(bad)
            self.assertNotEqual(inner_state(partial_sweep(bad), period), sweep(x))

    def test_outer_terminal_parity_does_not_replace_inner_observable(self):
        n = 4
        lifted = embed((n,) + (0,) * (n - 1), 11)
        inner = literal_stopped_cycle(lifted, len(lifted) - 3)
        outer = literal_stopped_cycle(lifted, len(lifted) - 1)
        self.assertEqual(inner['observed_parity'], 1)
        self.assertEqual(outer['observed_parity'], 0)

    def test_caps_and_invalid_inputs(self):
        y = embed((4, 0, 0, 0))
        result = literal_stopped_cycle(y, len(y) - 3, step_cap=1)
        self.assertEqual(result['status'], 'step_cap')
        self.assertNotIn('period', result)
        with self.assertRaises(ValueError):
            embed((1, 0))
        with self.assertRaises(ValueError):
            recover_count(4, 5, 11, 0)
        with self.assertRaises(ValueError):
            literal_stopped_cycle(y, len(y))


if __name__ == '__main__':
    unittest.main()
