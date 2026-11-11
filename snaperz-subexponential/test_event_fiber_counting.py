from collections import Counter
import json
from pathlib import Path
import unittest

from eroding_prefix import ErasureClassifier
from event_fiber_counting import (
    count_from_table, count_runs_from_tables, endpoint_table, literal_run_statistics,
)
from snaperz import reference_count, states, sweep


def literal_first_event(initial):
    state, time = initial, 0
    while True:
        state = sweep(state)
        time += 1
        if state[-1] == 1:
            return time, state
        if state == initial:
            return None


class EventFiberCountingTests(unittest.TestCase):
    def test_every_small_endpoint_and_section_clock(self):
        for n in range(1, 8):
            table, work = endpoint_table(n)
            fibres = Counter(table.values())
            for x in states(n):
                actual = literal_first_event(x)
                if actual is None:
                    self.assertNotIn(x, table)
                else:
                    time, target = actual
                    self.assertEqual(table[x], target)
                    if x[-1] == 1:
                        self.assertEqual(fibres[target], time)
            self.assertEqual(work['physical_sweeps'], work['domain_states_constructed'])

    def test_complete_counts_and_physical_midpoint_phase(self):
        saved = json.loads((Path(__file__).with_name('results')/'event-fiber-counting.json').read_text())
        for n in range(1, 10):
            table, work = endpoint_table(n)
            counted = count_from_table(n, table)
            self.assertEqual(counted['work']['section_clocks_retained'], 0)
            physical = reference_count(n)
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(counted[key], physical[key])
                self.assertEqual(counted[key], saved['rows'][n-1][key])
            self.assertEqual(work, saved['rows'][n-1]['relation_constructor_work'])

    def test_interior_phase_is_not_assigned_the_whole_gap(self):
        table, _ = endpoint_table(4)
        root = (4, 0, 0, 0)
        target = table[root]
        self.assertEqual(target, (1, 1, 1, 1))
        self.assertEqual(literal_first_event(root)[0], 3)
        self.assertEqual(Counter(table.values())[target], 6)

    def test_erodible_targets_have_only_erodible_true_preimages(self):
        classifier = ErasureClassifier()
        for n in range(1, 9):
            table, _ = endpoint_table(n)
            for x, y in table.items():
                self.assertEqual(classifier.classify(x)[0], classifier.classify(y)[0])

    def test_whole_run_counter_and_independent_run_lengths(self):
        previous = None
        for n in range(1, 10):
            table, _ = endpoint_table(n)
            counted = count_runs_from_tables(n, table, previous)
            self.assertEqual(counted['work']['run_intervals_retained'], 0)
            reference = reference_count(n)
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(counted[key], reference[key])
            initial = state = (1,)*n
            bits = []
            while not bits or state != initial:
                bits.append(state[-1])
                state = sweep(state)
            starts = sum(a == 0 and b == 1 for a, b in zip(bits[-1:]+bits[:-1], bits))
            self.assertEqual(counted['positive_runs'], starts if n > 1 else 1)
            self.assertEqual(counted['terminal_one_states'], sum(bits))
            measured = literal_run_statistics(n)
            for key in ('period', 'positive_runs', 'terminal_one_states',
                        'maximum_one_run', 'maximum_zero_run'):
                self.assertEqual(measured[key], counted[key])
            previous = table
        with self.assertRaises(ValueError):
            count_runs_from_tables(2, endpoint_table(2)[0])

    def test_explicit_constructor_budget(self):
        with self.assertRaises(ValueError):
            count_from_table(3, {(1, 1, 1): (2, 0, 1), (2, 0, 1): (2, 0, 1)})
        for width in (0, -1):
            with self.assertRaises(ValueError):
                endpoint_table(width)
        with self.assertRaises(ValueError):
            endpoint_table(12, max_states=100)
        self.assertEqual(literal_run_statistics(4, sweep_limit=1)['status'], 'sweep_limit')


if __name__ == '__main__':
    unittest.main()
