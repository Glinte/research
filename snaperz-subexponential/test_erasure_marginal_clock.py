import unittest

from erasure_marginal_clock import (
    clock, discover_canonical, distinguished_state, marginal, residual,
    universal_eroder,
)
from eroding_prefix import ErasureClassifier, ErasureLimit
from scalar_counter import streaming_count
from snaperz import states, sweep


class ErasureMarginalTests(unittest.TestCase):
    def test_all_small_erodible_edges_and_minimum(self):
        classifier = ErasureClassifier()
        for width in range(1, 9):
            minima = []
            for state in states(width):
                core, time = classifier.classify(state)
                if core:
                    continue
                self.assertGreaterEqual(time, width)
                if time == width:
                    minima.append(state)
                following = sweep(state)
                weight = marginal(classifier, following)
                self.assertGreaterEqual(weight, 0)
                self.assertEqual(1, time - clock(classifier, following) + weight)
                if width >= 2 and state[-1] == following[-1] == 1:
                    self.assertEqual(marginal(classifier, state), 0)
            self.assertEqual(minima, [universal_eroder(width)])

    def test_residual_clock_is_the_marginal(self):
        classifier = ErasureClassifier()
        for width in range(1, 8):
            for state in states(width):
                if state[-1] != 1 or classifier.classify(state)[0]:
                    continue
                result = residual(classifier, state, 10000)
                self.assertEqual(clock(classifier, result['state']),
                                 marginal(classifier, state))
                if width >= 3 and result['state']:
                    self.assertGreaterEqual(result['state'][0], 3)
                    self.assertEqual(result['state'][1:3], (0, 0))
                    self.assertGreaterEqual(marginal(classifier, state), 5)

    def test_complete_canonical_counts_and_root_contribution(self):
        classifier = ErasureClassifier()
        for width in range(1, 25):
            result = discover_canonical(width)
            reference = streaming_count(width)
            self.assertEqual(result['status'], 'complete')
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(result[key], reference[key])
            root = (width,) + (0,) * (width - 1)
            self.assertEqual(result['root_contribution'], clock(classifier, root))
            self.assertEqual(result['period_excess'] == 0, result['positive_count'] == 1)
            event = result['positive_events'][result['distinguished_event_index']]
            self.assertEqual(event['state'], distinguished_state(width))
            self.assertEqual(sum(row['physical_sweeps_to_next_positive']
                                 for row in result['positive_events']), result['period'])

    def test_sparse_weights_do_not_replace_terminal_parity(self):
        result = discover_canonical(18)
        self.assertEqual(result['positive_count'], 1)
        self.assertEqual(result['terminal_visits'], 218)
        self.assertEqual(result['period'], 468)
        small = discover_canonical(3)
        self.assertEqual(small['positive_count'] % 2, 1)
        self.assertEqual(small['epsilon'], 0)
        # Weights are not the physical durations of the positive-section arcs.
        result = discover_canonical(16)
        self.assertTrue(any(row['weight'] != row['physical_sweeps_to_next_positive']
                            for row in result['positive_events']))

    def test_positive_weight_need_not_reach_input_width(self):
        state = (1, 1, 2, 1, 0, 1)
        classifier = ErasureClassifier()
        self.assertEqual(clock(classifier, state), 13)
        self.assertEqual(clock(classifier, state[:-1]), 8)
        self.assertEqual(marginal(classifier, state), 5)
        self.assertEqual(residual(classifier, state, 8)['state'], (3, 0, 0))

    def test_caps_never_produce_a_period(self):
        for result in (discover_canonical(8, sweep_cap=1),
                       discover_canonical(8, state_cap=1)):
            self.assertNotEqual(result['status'], 'complete')
            self.assertNotIn('period', result)
            self.assertNotIn('pulses', result)
        classifier = ErasureClassifier()
        with self.assertRaises(ErasureLimit):
            residual(classifier, (1,) * 8, 0)

    def test_validation_and_non_erodible_rejection(self):
        for width in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                discover_canonical(width)
        with self.assertRaises(ValueError):
            marginal(ErasureClassifier(), (1, 2, 1, 0))
        with self.assertRaises(ValueError):
            marginal(ErasureClassifier(), ())
        with self.assertRaises(ValueError):
            residual(ErasureClassifier(), (2, 0), 10)


if __name__ == '__main__':
    unittest.main()
