import unittest

from completion_from_code import (
    assemble_code, completion_from_code, count_from_codes, deletion_code,
    weighted_power,
)
from erasure_completion_counter import completion
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance, streaming_count
from snaperz import catalan_number, states


class CompletionCodeTests(unittest.TestCase):
    def test_all_small_valid_codes_and_weighted_endpoints(self):
        classifier = ErasureClassifier()
        for width in range(1, 9):
            for state in states(width):
                core, clock = classifier.classify(state)
                if core:
                    continue
                result = completion_from_code(state, clock, 10000, retain_powers=True)
                self.assertEqual(result['status'], 'complete')
                reference = completion(state, clock)
                for key in ('clock', 'state', 'terminal_visits'):
                    self.assertEqual(result[key], reference[key])
                self.assertEqual(len(result['code_construction']['events']), width)
                for row in result['assembly']['powers']:
                    self.assertLess(row['suffix_width'], width)
                    self.assertLess(row['power']['requested_steps'],
                                    catalan_number(width - row['suffix_width']))

    def test_supplied_arrivals_match_a_literal_growing_queue(self):
        for code in ((), (1,), (7,), (1, 2, 3, 4), (2, 5, 6, 17), (1, 7, 19, 31, 32)):
            state = []
            arrivals = set(code)
            visits = 0
            for time in range(1, (code[-1] if code else 0) + 1):
                if time in arrivals:
                    state.insert(0, 1)
                _advance(state)
                visits += state[-1] if state else 0
            result = assemble_code(code, 10000)
            self.assertEqual(result['status'], 'complete')
            self.assertEqual(result['state'], tuple(state))
            self.assertEqual(result['terminal_visits'], visits)
            self.assertEqual(result['clock'], code[-1] if code else 0)

    def test_large_power_requires_a_paid_cycle_and_preserves_counts(self):
        state = (3, 0, 0)
        steps = 10**100 + 3
        result = weighted_power(state, steps, 9)
        current = list(state)
        period_count = 0
        for _ in range(5):
            _advance(current)
            period_count += current[-1]
        self.assertEqual(tuple(current), state)
        quotient, remainder = divmod(steps, 5)
        visits = quotient * period_count
        for _ in range(remainder):
            _advance(current)
            visits += current[-1]
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['observed_period'], 5)
        self.assertEqual(result['state'], tuple(current))
        self.assertEqual(result['terminal_visits'], visits)
        self.assertEqual(result['work']['sweeps'], 5 + remainder)
        self.assertEqual(result['work']['sweeps'] + result['work']['cycle_skipped_sweeps'], steps)
        self.assertEqual(weighted_power(state, steps, 4)['status'], 'sweep_cap')

    def test_complete_counter_charges_code_extraction(self):
        for width in range(1, 25):
            result = count_from_codes(width, retain_jumps=True)
            reference = streaming_count(width)
            self.assertEqual(result['status'], 'complete')
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(result[key], reference[key])
            self.assertEqual(result['work']['erasure_sweeps'],
                             result['period'] + result['seed']['clock'])
            self.assertEqual(sum(j['clock'] for j in result['jumps']), result['period'])
            self.assertEqual(sum(j['terminal_visits'] for j in result['jumps']),
                             result['terminal_visits'])
            self.assertEqual(result['work']['completion_queries'],
                             result['completed_cycle_jumps'] + 1)

    def test_budget_exhaustion_never_reports_a_completed_count(self):
        state = (3, 0, 0)
        self.assertEqual(deletion_code(state, 4)['status'], 'sweep_cap')
        self.assertEqual(completion_from_code(state, 4, 100)['status'], 'erasure_sweep_cap')
        self.assertEqual(completion_from_code(state, 5, 3)['status'], 'assembly_sweep_cap')
        self.assertEqual(completion_from_code(state, 5, 4)['state'], state)
        for erasure, assembly in ((0, 100), (9, 100), (10, 7)):
            result = count_from_codes(3, erasure, assembly)
            self.assertNotEqual(result['status'], 'complete')
            self.assertNotIn('period', result)
            self.assertNotIn('pulses', result)
        self.assertEqual(count_from_codes(3, 10, 8)['period'], 5)
        self.assertEqual(deletion_code((1, 2, 1, 0), 100)['status'], 'sweep_cap')

    def test_input_validation(self):
        for code in ((0,), (True,), (1, 1), (2, 1), (1.5,)):
            with self.assertRaises(ValueError):
                assemble_code(code, 100)
        for state in ((), (0, 2), (2, 1), (True,)):
            with self.assertRaises(ValueError):
                deletion_code(state, 100)
        for width in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                count_from_codes(width)
        with self.assertRaises(ValueError):
            assemble_code((1,), -1)
        with self.assertRaises(ValueError):
            assemble_code((1,), 10, retain_powers=1)


if __name__ == '__main__':
    unittest.main()
