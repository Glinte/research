import unittest

from erasure_completion_counter import completion, count_completions
from erasure_marginal_clock import discover_canonical
from eroding_prefix import ErasureClassifier, erase_step
from scalar_counter import _advance, streaming_count
from snaperz import states, sweep


class ErasureCompletionTests(unittest.TestCase):
    def test_all_small_erodible_completions(self):
        classifier = ErasureClassifier()
        for width in range(1, 8):
            for state in states(width):
                core, clock = classifier.classify(state)
                if core:
                    continue
                result = completion(state, clock)
                ordinary = list(state)
                eroding = state
                visits = 0
                for _ in range(clock):
                    _advance(ordinary)
                    eroding = erase_step(eroding)
                    visits += ordinary[-1]
                    self.assertEqual(tuple(ordinary[:len(eroding)]), eroding)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual(result['clock'], clock)
                self.assertEqual(result['state'], tuple(ordinary))
                self.assertEqual(result['terminal_visits'], visits)
                self.assertEqual(eroding, ())

    def test_canonical_counts_and_seed_exclusion(self):
        for width in range(1, 29):
            result = count_completions(width, retain_jumps=True)
            reference = streaming_count(width)
            self.assertEqual(result['status'], 'complete')
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(result[key], reference[key])
            self.assertEqual(result['work']['sweeps'], result['period'] + result['seed']['clock'])
            self.assertEqual(sum(r['clock'] for r in result['jumps']), result['period'])
            self.assertEqual(sum(r['terminal_visits'] for r in result['jumps']), result['terminal_visits'])
            self.assertEqual(result['jumps'][-1]['state'], result['seed']['state'])
            marginal = discover_canonical(width)
            self.assertLessEqual(result['completed_cycle_jumps'], marginal['positive_count'])
        self.assertEqual(count_completions(25)['completed_cycle_jumps'], 6)
        self.assertEqual(discover_canonical(25)['positive_count'], 7)

    def test_root_synchronizes_every_balanced_marker(self):
        for width in range(2, 10):
            root = (width,) + (0,) * (width - 1)
            orbit = [root]
            state = sweep(root)
            while state != root:
                orbit.append(state)
                state = sweep(state)
            for phase, state in enumerate(orbit):
                mass = 0
                markers = []
                for k, value in enumerate(state, 1):
                    mass += value
                    if mass == k:
                        markers.append(k)
                for _ in range(len(orbit) - phase):
                    state = sweep(state)
                    markers = [k - int(state[k - 1] > 0) for k in markers]
                    markers = [k or width for k in markers]
                    for k in markers:
                        self.assertEqual(sum(state[:k]), k)
                self.assertEqual(state, root)
                self.assertEqual(set(markers), {width})

    def test_general_erodible_completion_can_wind_twice(self):
        state = (3, 0, 0, 2, 0)
        result = completion(state, 10)
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['clock'], 10)
        self.assertEqual(result['state'], state)
        current = sweep(state)
        period = 1
        while current != state:
            current = sweep(current)
            period += 1
        self.assertEqual(period, 5)

    def test_caps_never_report_incomplete_counts(self):
        state = (3, 0, 0)
        result = completion(state, 4)
        self.assertEqual(result['status'], 'sweep_cap')
        self.assertNotIn('clock', result)
        self.assertEqual(completion(state, 5)['clock'], 5)
        for cap in (0, 4, 5, 9):
            result = count_completions(3, sweep_cap=cap)
            self.assertEqual(result['status'], 'sweep_cap')
            self.assertNotIn('period', result)
            self.assertNotIn('pulses', result)
        self.assertEqual(count_completions(3, sweep_cap=10)['period'], 5)
        self.assertEqual(completion((1, 2, 1, 0), 100)['status'], 'sweep_cap')

    def test_input_validation(self):
        for state in ((), (0, 2), (2, 1), (True,)):
            with self.assertRaises(ValueError):
                completion(state, 10)
        for width in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                count_completions(width)
        with self.assertRaises(ValueError):
            count_completions(3, retain_jumps=1)


if __name__ == '__main__':
    unittest.main()
