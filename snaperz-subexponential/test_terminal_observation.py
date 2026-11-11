import json
from pathlib import Path
import unittest

from eroding_prefix import ErasureClassifier
from snaperz import states, sweep
from terminal_observation import TerminalPartition, audit_width, closed_cycle, exact_controls


def literal_common_history(left, right):
    seen, length = set(), 0
    while (left, right) not in seen:
        if left[-1] != right[-1]:
            return length
        seen.add((left, right))
        left, right = sweep(left), sweep(right)
        length += 1
    return None


class TerminalObservationTests(unittest.TestCase):
    def test_stable_partition_against_literal_product_cycles(self):
        for n in range(1, 6):
            partition = TerminalPartition(states(n))
            for i, x in enumerate(partition.domain):
                for j, y in enumerate(partition.domain):
                    self.assertEqual(partition.common_history_length(i, j), literal_common_history(x, y))

    def test_autonomous_residual_factor_and_erodibility(self):
        classifier = ErasureClassifier()
        for n in range(1, 10):
            for x in states(n):
                core, _ = classifier.classify(x)
                y = sweep(x)
                tail = x[core:]
                self.assertEqual(classifier.classify(y)[0], core)
                self.assertEqual(classifier.classify(tail)[0], 0)
                self.assertEqual(y[core:], sweep(tail) if tail else ())
                self.assertEqual(x[-1], tail[-1] if tail else 0)

    def test_saved_finite_quotients_and_literal_window_counterexamples(self):
        result = json.loads(Path(__file__).with_name('results').joinpath('terminal-observation.json').read_text())
        classifier = ErasureClassifier()
        for row in result['rows']:
            if row['width'] <= 9:
                self.assertEqual(json.loads(json.dumps(audit_width(row['width'], classifier))), row)
            if row['width'] <= 11:
                self.assertTrue(row['history_classes_equal_residual_tails'])
                self.assertIsNone(row['erodible_alias'])
            else:
                self.assertFalse(row['history_classes_equal_residual_tails'])
                self.assertIsNotNone(row['erodible_alias'])
            self.assertIn(row['ambiguous_joint_root_color_classes'], (None, 0))
            witness = row['erasure_time_is_not_a_window_bound']
            if witness is None:
                continue
            x, y = tuple(witness['state']), tuple(witness['other_state'])
            self.assertEqual(classifier.classify(x), (0, witness['erasure_time']))
            self.assertEqual(classifier.classify(y)[0], witness['other_core_width'])
            shared = literal_common_history(x, y)
            self.assertEqual(shared, witness['matching_initial_bits'])
            self.assertEqual(shared+1, witness['required_prefix_length'])
            self.assertGreater(shared+1, witness['erasure_time'])
        self.assertIsNotNone(result['rows'][5]['erasure_time_is_not_a_window_bound'])

    def test_infinite_alias_and_hidden_phase_are_literal_closed_cycle_certificates(self):
        controls = exact_controls()
        pair = controls['identical_history_different_cycles']
        x, y = [tuple(record['state']) for record in pair['states']]
        self.assertIsNone(literal_common_history(x, y))
        self.assertNotEqual(pair['states'][0]['first_deletion_endpoint'],
                            pair['states'][1]['first_deletion_endpoint'])
        self.assertNotEqual(pair['states'][0]['erasure_time'], pair['states'][1]['erasure_time'])
        hidden = controls['terminal_period_misses_a_state_phase']
        x, y = tuple(hidden['state']), tuple(hidden['different_state_after_terminal_period'])
        self.assertNotEqual(x, y)
        self.assertIsNone(literal_common_history(x, y))
        self.assertEqual(len(closed_cycle(x)), 2*hidden['terminal_period'])
        self.assertEqual(ErasureClassifier().classify(x)[0], 0)
        saved = json.loads(Path(__file__).with_name('results').joinpath('terminal-observation.json').read_text())
        self.assertEqual(json.loads(json.dumps(controls)), saved['exact_counterexamples'])


if __name__ == '__main__':
    unittest.main()
