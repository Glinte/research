from collections import Counter
import json
from pathlib import Path
import unittest

from eroding_prefix import ErasureClassifier
from event_fiber_counting import count_from_table, endpoint_table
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

    def test_explicit_constructor_budget(self):
        for width in (0, -1):
            with self.assertRaises(ValueError):
                endpoint_table(width)
        with self.assertRaises(ValueError):
            endpoint_table(12, max_states=100)


if __name__ == '__main__':
    unittest.main()
